// Integration test: drive the same plane-strain uniaxial-extension setup as
// test_uniaxial_2d.cpp but build the BCs via the new high-level pipeline:
//
//     BoundarySpec  --(compileBoundarySpec)-->  BoundaryConditions  ->  Solver
//
// The point is end-to-end correctness, not a different physical scenario:
// if the Pk1st_11 reaction matches the same closed-form analytical value the
// uniaxial test computes, the spec / compile / solver path is wired up
// correctly. We exercise:
//   * named NodeSets registered on the Mesh ("left", "right", "topBottom",
//     "bottom");
//   * a "fix-to-zero" Dirichlet (compiled into BoundaryConditions::fixedDofs);
//   * a "prescribed displacement with ramp amplitude" Dirichlet (compiled
//     into BoundaryConditions::prescribedDisp);
//   * lookup of the "pull" RampAmplitude through BoundarySpec.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "bc/amplitude_curve.h"
#include "bc/boundary_spec.h"
#include "bc/compile_bcs.h"
#include "core/types.h"
#include "element/quad4.h"
#include "io/bc_json.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

int main()
{
	// Same iso-vol Neo-Hookean parameters as test_uniaxial_2d.cpp.
	const double mu  = 3.846e5;
	const double k   = 8.333e5;
	const double rho = 1000.0;
	auto material = std::make_shared<NeoHookean>(mu, k);

	// Unit square: nodes 0=(0,0), 1=(1,0), 2=(1,1), 3=(0,1).
	VectorXd X0(8);
	X0 << 0.0, 0.0,
	      1.0, 0.0,
	      1.0, 1.0,
	      0.0, 1.0;

	Quadrature quad = quadratureQuad1Pt();
	const double kHg = 0.01 * mu;
	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(std::make_unique<Quad4>(
		std::array<int, 4>{0, 1, 2, 3}, quad,
		ProblemType::PlaneStrain, kHg));
	Mesh mesh(/*dim=*/2, X0, std::move(elements), material, rho);

	// Register node sets the BoundarySpec will reference by name.
	mesh.addNodeSet("left",      {0, 3});      // left face, x = 0
	mesh.addNodeSet("right",     {1, 2});      // right face, x = 1
	mesh.addNodeSet("bottom",    {0, 1});      // bottom face, y = 0
	mesh.addNodeSet("top",       {2, 3});      // top face,    y = 1

	// An offset and a non-unit length make the reference-coordinate factor
	// distinguishable from either a constant or unnormalised y.
	{
		const auto spatialSpec = parseBoundarySpecFromJsonString(R"({
			"amplitudes": {"ramp": {"type": "ramp", "t0": 0, "t1": 1, "v0": 0, "v1": 1}},
			"boundary": [{"kind": "dirichlet", "group": "right", "fix": ["x"],
			              "value": 0.02, "amplitude": "ramp",
			              "coordinate_scale": {"axis": "y", "origin": -1, "length": 2}}]
		})");
		const auto spatialBcs = compileBoundarySpec(spatialSpec, mesh);
		const auto& disp = spatialBcs.prescribedDisp;
		if (disp.size() != 2 || disp[0].dof != 2 || disp[1].dof != 4
			|| std::abs(disp[0].displacement(0.5) - 0.005) > 1e-12
			|| std::abs(disp[1].displacement(0.5) - 0.01) > 1e-12) {
			std::printf("FAIL: coordinate-dependent Dirichlet displacement\n");
			return EXIT_FAILURE;
		}
	}

	// Time stepping: same as the legacy test (kinematically prescribed run,
	// CFL is not the binding constraint here).
	const double dt = 1.0e-3;
	const int nSteps = 1000;
	const double tEnd = nSteps * dt;
	const double lambda1 = 1.5;

	// Build the spec by hand (in real use the JSON parser returns this).
	BoundarySpec spec;
	spec.amplitudes.emplace("pull",
		std::make_unique<RampAmplitude>(0.0, tEnd, 0.0, 1.0));

	// Fix left x.
	{
		DirichletBc d;
		d.groupName = "left";
		d.fixed = {true, false, false};
		spec.dirichlet.push_back(std::move(d));
	}
	// Fix bottom y, top y (lateral confinement).
	{
		DirichletBc d;
		d.groupName = "bottom";
		d.fixed = {false, true, false};
		spec.dirichlet.push_back(std::move(d));
	}
	{
		DirichletBc d;
		d.groupName = "top";
		d.fixed = {false, true, false};
		spec.dirichlet.push_back(std::move(d));
	}
	// Prescribe right x = (lambda1 - 1) * pull(t).
	{
		DirichletBc d;
		d.groupName = "right";
		d.fixed = {true, false, false};
		d.baseValue = Vector3d(lambda1 - 1.0, 0.0, 0.0);
		d.amplitudeName = "pull";
		spec.dirichlet.push_back(std::move(d));
	}

	BoundaryConditions bcs = compileBoundarySpec(spec, mesh);

	// Sanity-check the compilation: 6 fixed-zero DOFs (2 left.x, 2 bottom.y,
	// 2 top.y) and 2 prescribed DOFs on the right face.
	if (bcs.fixedDofs.size() != 6) {
		std::printf("FAIL: expected 6 fixed DOFs, got %zu\n", bcs.fixedDofs.size());
		return EXIT_FAILURE;
	}
	if (bcs.prescribedDisp.size() != 2) {
		std::printf("FAIL: expected 2 prescribed DOFs, got %zu\n",
			bcs.prescribedDisp.size());
		return EXIT_FAILURE;
	}

	TimeStepping ts;
	ts.dt = dt;
	ts.tEnd = tEnd;
	// No observers attached → no VTK from this test.

	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);
	solver.run();

	// Pk1st_11 reaction on the right face (analytical formula derived in
	// test_uniaxial_2d.cpp — iso-vol Neo-Hookean, F = diag(L,1,1)).
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);
	const double Pk1st11_sim = fInt(2) + fInt(4);

	const double L = lambda1;
	const double L2 = L * L;
	const double Pk2nd11 = (2.0 * mu / 3.0) * std::pow(L, -8.0 / 3.0) * (L2 - 1.0)
	                    + (k / 10.0) * (std::pow(L, 3.0) - std::pow(L, -7.0));
	const double Pk1st11_analytical = L * Pk2nd11;

	const double relError = std::abs(Pk1st11_sim - Pk1st11_analytical)
	                      / std::abs(Pk1st11_analytical);

	std::printf("=== test_dirichlet_via_spec ===\n");
	std::printf("  Pk1st_11 analyt.   = %.6e\n", Pk1st11_analytical);
	std::printf("  Pk1st_11 simulated = %.6e\n", Pk1st11_sim);
	std::printf("  rel error          = %.3e\n", relError);

	const double tol = 1.0e-6;
	if (relError > tol) {
		std::printf("FAIL: rel error %.3e exceeds %.1e\n", relError, tol);
		return EXIT_FAILURE;
	}
	std::printf("PASS\n");
	return EXIT_SUCCESS;
}
