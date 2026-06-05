#pragma once

// Shared setup for the 3D cantilever-beam bending tests — full analogue
// of tests/beam_bending/2d/beam_common.h but with Hex8 elements.
//
// All three tests in this folder use the same geometry, material, BCs and
// time stepping. They differ only in the element quadrature rule and
// whether Ganzenmueller hourglass stabilization is enabled:
//
//   1) test_beam_full_integration (3d)  — 2x2x2 quadrature, no hourglass.
//   2) test_beam_reduced_no_stab  (3d)  — 1-pt quadrature, no hourglass
//                                         (expected to exhibit hourglass).
//   3) test_beam_reduced_with_stab(3d)  — 1-pt quadrature + Ganzenmueller
//                                         stabilization.
//
// Geometry (box, thickness W along z):
//   length L = 10,   height H = 1,   width W = 1
//   nx = 20,   ny = 2,   nz = 2
//
// Loading: all nodes on the top-right edge (x = L, y = H, 0 <= z <= W)
// are prescribed the same downward y-displacement following a half-cosine
// from 0 to deltaTip across the full simulation interval; their x- and
// z-DOFs remain free. Left face is fully clamped in all three components.
// Every other right-face DOF is free — the beam draws inward naturally as
// it bends.
//
// The run helper writes a VTK time-series plus a history.csv with (t,
// tip_uy, tip_fy) so plot_force_displacement.py can overlay the three
// integration schemes on a single F vs u_y plot.

#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <memory>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/hex8.h"
#include "io/output_fields_standard.h"
#include "io/vtk_snapshot_observer.h"
#include "io/vtk_writer.h"
#include "solver/step_observer.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

namespace beam3d {

struct Geometry {
	// Long, slender 3D cantilever. Two elements through each lateral
	// dimension (height and width) — enough to resolve bending strain and
	// still let the 1-pt-integrated elements be vulnerable to the spurious
	// hourglass mode, mirroring the 2D setup.
	double length = 10.0;
	double height = 1.0;
	double width  = 1.0;
	int    nx     = 100;
	int    ny     = 10;
	int    nz     = 10;

	int numNodesX() const { return nx + 1; }
	int numNodesY() const { return ny + 1; }
	int numNodesZ() const { return nz + 1; }
	int numNodes()  const { return numNodesX() * numNodesY() * numNodesZ(); }
	int numElems()  const { return nx * ny * nz; }

	int nodeId(int i, int j, int k) const {
		return k * numNodesX() * numNodesY() + j * numNodesX() + i;
	}
};

struct Material {
	double mu  = 1.0;
	double k   = 2.0;
	double rho = 1.0e-6;
};

struct Loading {
	double deltaTip = -2.5;
	double tEnd = 2.0;
	double dt   = 2.0e-5;
};

inline VectorXd buildReferenceCoords(const Geometry& g) {
	VectorXd X0(3 * g.numNodes());
	const double dx = g.length / g.nx;
	const double dy = g.height / g.ny;
	const double dz = g.width  / g.nz;
	for (int k = 0; k < g.numNodesZ(); ++k) {
		for (int j = 0; j < g.numNodesY(); ++j) {
			for (int i = 0; i < g.numNodesX(); ++i) {
				int n = g.nodeId(i, j, k);
				X0(3 * n + 0) = i * dx;
				X0(3 * n + 1) = j * dy;
				X0(3 * n + 2) = k * dz;
			}
		}
	}
	return X0;
}

inline std::vector<std::unique_ptr<Element>> buildElements(
	const Geometry& g,
	const Quadrature& quad,
	double hourglassStiffness)
{
	std::vector<std::unique_ptr<Element>> elems;
	elems.reserve(g.numElems());
	for (int k = 0; k < g.nz; ++k) {
		for (int j = 0; j < g.ny; ++j) {
			for (int i = 0; i < g.nx; ++i) {
				// VTK Hex8 node ordering (matches Hex8::computeShape):
				//   bottom face (zeta = -1) CCW then top face CCW.
				std::array<int, 8> conn = {
					g.nodeId(i,     j,     k    ),
					g.nodeId(i + 1, j,     k    ),
					g.nodeId(i + 1, j + 1, k    ),
					g.nodeId(i,     j + 1, k    ),
					g.nodeId(i,     j,     k + 1),
					g.nodeId(i + 1, j,     k + 1),
					g.nodeId(i + 1, j + 1, k + 1),
					g.nodeId(i,     j + 1, k + 1)
				};
				elems.push_back(std::make_unique<Hex8>(
					conn, quad, hourglassStiffness));
			}
		}
	}
	return elems;
}

// Half-cosine displacement ramp from 0 to delta over [0, tEnd] with zero
// velocity at both endpoints (no impulsive kick).
inline std::function<double(double)> makeCosineRamp(double tEnd, double delta)
{
	return [tEnd, delta](double t) {
		if (t <= 0.0)   return 0.0;
		if (t >= tEnd)  return delta;
		const double s = 0.5 * (1.0 - std::cos(std::numbers::pi * t / tEnd));
		return delta * s;
	};
}

// Boundary conditions: clamp the left face (x = 0) in all three
// components, then drive the y-DOF of every node on the top-right edge
// (x = L, y = H, all z) with the same half-cosine ramp. Those nodes'
// x- and z-DOFs are left free; all other right-face DOFs are fully free
// — the beam draws inward naturally and can bulge along the thickness.
inline BoundaryConditions buildEdgeLoadBCs(
	const Geometry& g,
	const Loading& load)
{
	BoundaryConditions bcs;

	// Left face: clamp all three components on every (j, k) node.
	for (int k = 0; k < g.numNodesZ(); ++k) {
		for (int j = 0; j < g.numNodesY(); ++j) {
			int n = g.nodeId(0, j, k);
			bcs.fixedDofs.push_back(3 * n + 0);
			bcs.fixedDofs.push_back(3 * n + 1);
			bcs.fixedDofs.push_back(3 * n + 2);
		}
	}

	// Top-right edge nodes: prescribe y, leave x and z free.
	auto ramp = makeCosineRamp(load.tEnd, load.deltaTip);
	for (int k = 0; k < g.numNodesZ(); ++k) {
		int n = g.nodeId(g.nx, g.ny, k);
		bcs.prescribedDisp.push_back({3 * n + 1, ramp});
	}
	return bcs;
}

// Tip reaction: sum of f_int_y over all nodes on the loaded edge.
inline double computeTipReactionY(
	SerialAssembler& assembler, Mesh& mesh, const Geometry& g)
{
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);
	double fy = 0.0;
	for (int k = 0; k < g.numNodesZ(); ++k) {
		int n = g.nodeId(g.nx, g.ny, k);
		fy += fInt(3 * n + 1);
	}
	return fy;
}

struct RunResult {
	double tipReactionY = 0.0;
	double maxTipDisplacement = 0.0;
	bool   simulationFinite = true;
	// Wall-clock seconds spent inside solver.run() — excludes mesh build,
	// VTK finalize, and the post-run reaction probe.
	double elapsedSeconds = 0.0;
};

// Drive the full 3D simulation for one choice of (quadrature,
// hourglassStiffness). Writes VTK snapshots and a history.csv to
// output/<vtkStem>/; returns post-simulation diagnostics.
inline RunResult runBeam(
	const std::string& label,
	const std::string& vtkStem,
	const Quadrature& quad,
	double hourglassStiffness,
	BoundaryConditions bcs,
	const Geometry& geom = {},
	const Material& mat  = {},
	const Loading&  load = {})
{
	auto material = std::make_shared<NeoHookean>(mat.mu, mat.k);
	VectorXd X0 = buildReferenceCoords(geom);
	auto elems   = buildElements(geom, quad, hourglassStiffness);
	Mesh mesh(/*dim=*/3, X0, std::move(elems), material, mat.rho);

	const double dt = load.dt;
	const int nSteps = static_cast<int>(std::ceil(load.tEnd / dt));
	const double tEnd = nSteps * dt;

	TimeStepping ts;
	ts.dt = dt;
	ts.tEnd = tEnd;
	const int snapshotStride = std::max(1, nSteps / 100);

	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

	VtkWriter writer("output/" + vtkStem, vtkStem);
	{
		std::vector<std::unique_ptr<OutputField>> cellFields;
		cellFields.push_back(std::make_unique<CauchyStressField>());
		cellFields.push_back(std::make_unique<VonMisesField>());
		writer.setCellFields(std::move(cellFields));
	}
	solver.addObserver(std::make_shared<VtkSnapshotObserver>(
		std::move(writer), snapshotStride));

	// History log: tip displacement + reaction summed over loaded edge.
	const int nProbeTip = geom.nodeId(geom.nx, geom.ny, 0);
	auto histFile = std::make_shared<std::ofstream>(
		"output/" + vtkStem + "/history.csv");
	*histFile << "t,tip_uy,tip_fy\n";
	solver.addObserver(std::make_shared<LambdaObserver>(
		[histFile, geomCopy = geom, nProbeTip, snapshotStride](
			int step, double t, const StepContext& ctx) {
			if (step == 0 || step % snapshotStride != 0) return;
			double uy = ctx.mesh.u()(3 * nProbeTip + 1);
			double fy = 0.0;
			for (int k = 0; k < geomCopy.numNodesZ(); ++k) {
				int n = geomCopy.nodeId(geomCopy.nx, geomCopy.ny, k);
				fy += ctx.fInt(3 * n + 1) - ctx.fExt(3 * n + 1);
			}
			*histFile << t << "," << uy << "," << fy << "\n";
		}));

	const auto tStart = std::chrono::steady_clock::now();
	solver.run();
	const auto tStop = std::chrono::steady_clock::now();
	const double elapsedSeconds =
		std::chrono::duration<double>(tStop - tStart).count();
	// writer + histFile finalised automatically by observers' finalize().

	RunResult r;
	r.elapsedSeconds = elapsedSeconds;
	r.tipReactionY = computeTipReactionY(assembler, mesh, geom);
	double uMax = 0.0;
	const VectorXd& u = mesh.u();
	for (int i = 0; i < u.size(); ++i) {
		if (!std::isfinite(u(i))) { r.simulationFinite = false; break; }
		uMax = std::max(uMax, std::abs(u(i)));
	}
	r.maxTipDisplacement = uMax;

	std::printf("[%s]\n", label.c_str());
	std::printf("  dt                  = %.3e  (nSteps = %d)\n", dt, nSteps);
	std::printf("  tip reaction Fy     = %.6e\n", r.tipReactionY);
	std::printf("  max |u| in field    = %.6e\n", r.maxTipDisplacement);
	std::printf("  simulation finite?  = %s\n",
		r.simulationFinite ? "yes" : "NO (NaN/Inf)");
	std::printf("  wall time           = %.3f s  (%.2f us/step)\n",
		r.elapsedSeconds, 1e6 * r.elapsedSeconds / std::max(1, nSteps));
	return r;
}

} // namespace beam3d
