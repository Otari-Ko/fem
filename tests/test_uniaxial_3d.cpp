// Large-strain laterally-confined uniaxial extension: Hex8, 3D, iso-vol
// Neo-Hookean with Hartmann-Neff volumetric potential.
//
// F = diag(lambda_1, 1, 1) is imposed throughout the element: longitudinal
// stretch lambda_1 on the x face and both lateral faces held at lambda = 1.
// Confined kinematics keep the analytical Pk1st in closed form; the
// traction-free lateral stretch in the iso-vol split is transcendental in
// lambda_1 and therefore not a useful benchmark reference.
//
// Analytical stress for F = diag(L, 1, 1):
//   C = diag(L^2, 1, 1),  J = L,  I_1 = L^2 + 2.
//   Pk2nd_11 = (2G/3) L^{-8/3} (L^2 - 1) + (K/10) (L^3 - L^{-7})
//   Pk2nd_22 = Pk2nd_33 = -(G/3) L^{-2/3} (L^2 - 1) + (K/10)(L^5 - L^{-5})
//   Pk1st_11 = L * Pk2nd_11,   Pk1st_22 = Pk1st_33 = Pk2nd_22 (F_ii = 1).

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/hex8.h"
#include "io/vtk_snapshot_observer.h"
#include "io/vtk_writer.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

int main()
{
	const double mu  = 3.846e5;   // nu = 0.3, E = 1e6 equivalent
	const double k   = 8.333e5;
	const double rho = 1000.0;
	auto material = std::make_shared<NeoHookean>(mu, k);

	// Unit cube with VTK Hex8 node ordering.
	VectorXd X0(24);
	X0 << 0,0,0,  1,0,0,  1,1,0,  0,1,0,
	      0,0,1,  1,0,1,  1,1,1,  0,1,1;

	Quadrature quad = quadratureHex1Pt();
	const double kHg = 0.01 * mu;
	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(std::make_unique<Hex8>(
		std::array<int, 8>{0,1,2,3,4,5,6,7}, quad, kHg));
	Mesh mesh(/*dim=*/3, X0, std::move(elements), material, rho);

	const double lambda1 = 1.5;

	// Fully kinematic BCs: dt purely sets the ramp resolution, not CFL.
	const double dt = 1.0e-3;
	const int nSteps = 1000;
	const double tEnd = nSteps * dt;

	const double vPullX = (lambda1 - 1.0) / tEnd;

	auto D = [](int n, int c) { return 3 * n + c; };

	BoundaryConditions bcs;
	// Fix x on the left face (nodes 0, 3, 4, 7).
	for (int n : {0, 3, 4, 7}) bcs.fixedDofs.push_back(D(n, 0));
	// Fix y on the bottom face (nodes 0, 1, 4, 5).
	for (int n : {0, 1, 4, 5}) bcs.fixedDofs.push_back(D(n, 1));
	// Fix z on the back face (nodes 0, 1, 2, 3).
	for (int n : {0, 1, 2, 3}) bcs.fixedDofs.push_back(D(n, 2));
	// Confine the top face y and the front face z — every lateral DOF is
	// held at 0 so lambda_2 = lambda_3 = 1 throughout.
	for (int n : {2, 3, 6, 7}) bcs.fixedDofs.push_back(D(n, 1));
	for (int n : {4, 5, 6, 7}) bcs.fixedDofs.push_back(D(n, 2));

	// Prescribe longitudinal stretch on the right face (nodes 1, 2, 5, 6).
	auto dispX = [vPullX](double t) { return vPullX * t; };
	for (int n : {1, 2, 5, 6}) bcs.prescribedDisp.push_back({D(n, 0), dispX});

	TimeStepping ts;
	ts.dt = dt;
	ts.tEnd = tEnd;

	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

	VtkWriter writer("output/uniaxial_3d", "uniaxial_3d");
	solver.addObserver(std::make_shared<VtkSnapshotObserver>(
		std::move(writer), /*everyNSteps=*/50));
	solver.run();

	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);

	// Reference face areas are 1x1 = 1 for the unit cube.
	double Pk1st11_sim = 0.0;
	for (int n : {1, 2, 5, 6}) Pk1st11_sim += fInt(D(n, 0));
	double Pk1st22_sim = 0.0;
	for (int n : {2, 3, 6, 7}) Pk1st22_sim += fInt(D(n, 1));
	double Pk1st33_sim = 0.0;
	for (int n : {4, 5, 6, 7}) Pk1st33_sim += fInt(D(n, 2));

	// Analytical Pk1st for F = diag(lambda_1, 1, 1).
	const double L = lambda1;
	const double L2 = L * L;
	const double Pk2nd11 = (2.0 * mu / 3.0) * std::pow(L, -8.0 / 3.0) * (L2 - 1.0)
	                    + (k / 10.0) * (std::pow(L, 3.0) - std::pow(L, -7.0));
	const double Pk1st11_analytical = L * Pk2nd11;

	const double Pk2ndLat = -(mu / 3.0) * std::pow(L, -2.0 / 3.0) * (L2 - 1.0)
	                     + (k / 10.0) * (std::pow(L, 5.0) - std::pow(L, -5.0));
	const double Pk1stLat_analytical = Pk2ndLat;  // F_lat = 1

	double relError11 = std::abs(Pk1st11_sim - Pk1st11_analytical)
	                  / std::abs(Pk1st11_analytical);
	double relError22 = std::abs(Pk1st22_sim - Pk1stLat_analytical)
	                  / std::abs(Pk1stLat_analytical);
	double relError33 = std::abs(Pk1st33_sim - Pk1stLat_analytical)
	                  / std::abs(Pk1stLat_analytical);

	std::printf("=== test_uniaxial_3d (3D, lateral-confined) ===\n");
	std::printf("  lambda_1            = %.4f\n", lambda1);
	std::printf("  Pk1st_11 analyt.    = %.6e\n", Pk1st11_analytical);
	std::printf("  Pk1st_11 simulated  = %.6e\n", Pk1st11_sim);
	std::printf("  Pk1st_22 analyt.    = %.6e\n", Pk1stLat_analytical);
	std::printf("  Pk1st_22 simulated  = %.6e\n", Pk1st22_sim);
	std::printf("  Pk1st_33 simulated  = %.6e\n", Pk1st33_sim);
	std::printf("  rel error 11/22/33  = %.3e / %.3e / %.3e\n",
		relError11, relError22, relError33);

	const double tol = 1.0e-6;
	if (relError11 > tol || relError22 > tol || relError33 > tol) {
		std::printf("FAIL: some stress component exceeds tol %.1e\n", tol);
		return EXIT_FAILURE;
	}
	std::printf("PASS\n");
	return EXIT_SUCCESS;
}
