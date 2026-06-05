#pragma once

// Shared setup for the 2D cantilever-beam bending tests.
//
// All three tests in this folder use the same slender beam, material,
// boundary conditions, and time stepping. They differ only in the element
// quadrature rule and whether Ganzenmueller hourglass stabilization is
// enabled:
//
//   1) test_beam_full_integration       — 2x2 quadrature, no hourglass.
//   2) test_beam_reduced_no_stab        — 1-pt quadrature, no hourglass
//                                         (expected to exhibit hourglass).
//   3) test_beam_reduced_with_stab      — 1-pt quadrature + Ganzenmueller
//                                         stabilization.
//
// Geometry (plane strain, thickness = 1):
//   length  L = 10
//   height  H = 1
//   grid    Nx x Ny = 20 x 2 elements (slender cantilever; see Geometry for
//                                      the rationale behind the aspect ratio).
//
// Loading: only the single top-right corner node is prescribed a
// y-displacement that follows a half-cosine from 0 to deltaTip spanning
// the full simulation interval — the prescribed velocity vanishes at both
// ends, so no impulsive kick is injected. Every other right-face DOF is
// left free. Left-face nodes are fully clamped. This concentrated point
// load cannot be absorbed by uniform-through-thickness axial strain
// layer-by-layer, so it excites the hourglass mode even with more than
// one element through the thickness.
//
// The run helper writes a VTK time-series so the deformed configuration —
// and in particular the characteristic zigzag hourglass pattern in case 2 —
// can be inspected in ParaView.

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
#include "core/problem_type.h"
#include "core/types.h"
#include "element/quad4.h"
#include "io/output_fields_standard.h"
#include "io/vtk_snapshot_observer.h"
#include "io/vtk_writer.h"
#include "solver/step_observer.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

namespace beam {

struct Geometry {
	// Long, slender cantilever. Two elements through the thickness are enough
	// to resolve the through-thickness bending strain while still leaving the
	// 1-pt-integrated elements vulnerable to the spurious hourglass mode —
	// so unstabilized reduced integration develops a visually obvious
	// zigzag, stabilized reduced integration recovers smooth bending, and
	// full 2x2 integration shows shear locking. That three-way contrast is
	// the pedagogical point of the comparison.
	double length = 10.0;
	double height = 1.0;
	int    nx     = 100;
	int    ny     = 10;

	int numNodesX() const { return nx + 1; }
	int numNodesY() const { return ny + 1; }
	int numNodes()  const { return numNodesX() * numNodesY(); }
	int numElems()  const { return nx * ny; }

	int nodeId(int i, int j) const { return j * numNodesX() + i; }
};

struct Material {
	double mu  = 1;
	double k   = 2;
	double rho = 1e-6;
};

struct Loading {
	// Downward tip displacement (negative -> pulled down).
	double deltaTip = -2.5;
	double tEnd = 2.0;
	double dt = 2.0e-5;
};

// Build the reference-configuration node coordinates for the beam.
inline VectorXd buildReferenceCoords(const Geometry& g) {
	VectorXd X0(2 * g.numNodes());
	const double dx = g.length / g.nx;
	const double dy = g.height / g.ny;
	for (int j = 0; j < g.numNodesY(); ++j) {
		for (int i = 0; i < g.numNodesX(); ++i) {
			int n = g.nodeId(i, j);
			X0(2 * n + 0) = i * dx;
			X0(2 * n + 1) = j * dy;
		}
	}
	return X0;
}

// Build the Quad4 element list with the supplied quadrature and hourglass
// stiffness. The stiffness is ignored (asserted zero) when the quadrature has
// more than one point, so the caller must pair 1-pt with a positive kHg only
// when stabilization is desired.
inline std::vector<std::unique_ptr<Element>> buildElements(
	const Geometry& g,
	const Quadrature& quad,
	double hourglassStiffness)
{
	std::vector<std::unique_ptr<Element>> elems;
	elems.reserve(g.numElems());
	for (int j = 0; j < g.ny; ++j) {
		for (int i = 0; i < g.nx; ++i) {
			std::array<int, 4> conn = {
				g.nodeId(i,     j),
				g.nodeId(i + 1, j),
				g.nodeId(i + 1, j + 1),
				g.nodeId(i,     j + 1)
			};
			elems.push_back(std::make_unique<Quad4>(
				conn, quad, ProblemType::PlaneStrain, hourglassStiffness));
		}
	}
	return elems;
}

// Half-cosine displacement ramp from 0 to delta over [0, tEnd] with zero
// velocity at both endpoints, so the BC injects no impulsive kick. Returned
// as a std::function for storage inside BoundaryConditions::prescribedDisp.
inline std::function<double(double)> makeCosineRamp(double tEnd, double delta)
{
	return [tEnd, delta](double t) {
		if (t <= 0.0)   return 0.0;
		if (t >= tEnd)  return delta;
		const double s = 0.5 * (1.0 - std::cos(std::numbers::pi * t / tEnd));
		return delta * s;
	};
}

// Boundary conditions: clamp the left face, then drive only the single
// top-right corner node of the mesh down by deltaTip. Every other
// right-face node is left completely free. Physically this is a
// concentrated corner load; kinematically it cannot be carried
// layer-by-layer via uniform axial strain the way a distributed tip
// displacement can, so with Ny >= 2 the cheapest deformation path for 1-pt
// integrated elements is the hourglass mode.
inline BoundaryConditions buildPointLoadBCs(
	const Geometry& g,
	const Loading& load)
{
	BoundaryConditions bcs;

	// Left face: clamp both components.
	for (int j = 0; j < g.numNodesY(); ++j) {
		int n = g.nodeId(0, j);
		bcs.fixedDofs.push_back(2 * n + 0);
		bcs.fixedDofs.push_back(2 * n + 1);
	}

	// Top-right corner node: y-DOF driven down, x-DOF left free so the BC
	// acts as a pure vertical point load. The corner is allowed to draw
	// inward naturally as the beam bends — no horizontal reaction is
	// imposed. No extra constraint is needed either: the fully clamped
	// left face already eliminates every rigid-body mode.
	const int nTip = g.nodeId(g.nx, g.ny);
	bcs.prescribedDisp.push_back({2 * nTip + 1, makeCosineRamp(load.tEnd, load.deltaTip)});
	return bcs;
}

// Collect the y-reaction at the top-right corner node — the single DOF
// whose displacement we prescribe. With the solver quasi-statically
// balanced this equals the external force that would have to be applied
// there to hold the corner at deltaTip, i.e. the point load carried by
// the beam. The other right-face nodes are free and their internal force
// is balanced by inertia, so they are not part of this reaction.
inline double computeTipReactionY(
	SerialAssembler& assembler, Mesh& mesh, const Geometry& g)
{
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);
	const int nTip = g.nodeId(g.nx, g.ny);
	return fInt(2 * nTip + 1);
}

struct RunResult {
	double tipReactionY = 0.0;
	double maxTipDisplacement = 0.0;
	bool   simulationFinite = true;
	// Wall-clock seconds spent inside solver.run() — excludes mesh build,
	// VTK finalize, and the post-run reaction probe.
	double elapsedSeconds = 0.0;
};

// Drive the full simulation for one choice of (quadrature, hourglassStiffness).
// Writes VTK snapshots under output/<vtkStem>/ and returns post-simulation
// diagnostics. The caller supplies the boundary conditions so that the same
// element/material/time-integration pipeline can be reused both with the
// distributed-tip setup (buildBCs) and the point-load setup
// (buildPointLoadBCs).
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
	Mesh mesh(/*dim=*/2, X0, std::move(elems), material, mat.rho);

	// Time stepping is taken directly from Loading — see Loading::dt for
	// the rationale of picking dt manually rather than via a material
	// wave-speed estimate.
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

	// History log: (time, tip y-displacement, tip y-reaction) per snapshot.
	// Reaction recovered from the just-computed fInt directly in the
	// StepContext — no extra re-assembly needed.
	const int nTip = geom.nodeId(geom.nx, geom.ny);
	auto histFile = std::make_shared<std::ofstream>(
		"output/" + vtkStem + "/history.csv");
	*histFile << "t,tip_uy,tip_fy\n";
	solver.addObserver(std::make_shared<LambdaObserver>(
		[histFile, nTip, snapshotStride](int step, double t, const StepContext& ctx) {
			if (step == 0 || step % snapshotStride != 0) return;
			double uy = ctx.mesh.u()(2 * nTip + 1);
			double fy = ctx.fInt(2 * nTip + 1) - ctx.fExt(2 * nTip + 1);
			*histFile << t << "," << uy << "," << fy << "\n";
		}));

	const auto tStart = std::chrono::steady_clock::now();
	solver.run();
	const auto tStop = std::chrono::steady_clock::now();
	const double elapsedSeconds =
		std::chrono::duration<double>(tStop - tStart).count();

	// VtkWriter is now owned by VtkSnapshotObserver and finalised
	// automatically by solver.run(); histFile is owned by the LambdaObserver
	// (shared_ptr) and closes on its destruction.

	RunResult r;
	r.elapsedSeconds = elapsedSeconds;
	r.tipReactionY = computeTipReactionY(assembler, mesh, geom);

	double uMax = 0.0;
	const VectorXd& u = mesh.u();
	for (int k = 0; k < u.size(); ++k) {
		if (!std::isfinite(u(k))) { r.simulationFinite = false; break; }
		uMax = std::max(uMax, std::abs(u(k)));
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

} // namespace beam
