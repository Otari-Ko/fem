// Large-strain laterally-confined uniaxial extension: Quad4, plane strain,
// iso-vol Neo-Hookean with Hartmann-Neff volumetric potential.
//
// The x face of the unit square is stretched to lambda_1 = 1.5 (50 %
// extension); the lateral (y) face is held at lambda_2 = 1. Plane strain
// already fixes lambda_3 = 1, so the imposed F is diag(lambda_1, 1, 1)
// throughout the element. This deliberately uses confined kinematics
// rather than a traction-free lateral face because the new iso-vol split
// makes the traction-free lateral stretch transcendental in lambda_1 —
// not a productive hoop to jump through when we just want a closed-form
// stress check.
//
// Analytical stress for F = diag(L, 1, 1), iso-vol Neo-Hookean:
//   C = diag(L^2, 1, 1),  J = L,  I_1 = L^2 + 2.
//   Pk2nd_11 = G J^{-2/3} [ 1 - I_1 / (3 L^2) ]
//              + (K/10) (J^5 - J^{-5}) / L^2
//            = (2G/3) L^{-8/3} (L^2 - 1) + (K/10) (L^3 - L^{-7})
//   Pk2nd_22 = G J^{-2/3} [ 1 - I_1 / 3 ]
//              + (K/10) (J^5 - J^{-5})
//            = -(G/3) L^{-2/3} (L^2 - 1) + (K/10) (L^5 - L^{-5})
//   Pk1st_ii = F_ii Pk2nd_ii  (diagonal F)  =>  Pk1st_11 = L Pk2nd_11,
//                                               Pk1st_22 = Pk2nd_22.
//
// Verification:
//   * Pk1st_11 = (f_x(n1) + f_x(n2)) / A_ref must match the analytical
//     value (longitudinal face reference area = L_y * thickness = 1).
//   * Pk1st_22 = (f_y(n2) + f_y(n3)) / A_ref must match the analytical
//     value on the confined lateral face (not zero here: confined ≠
//     traction-free).

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/quad4.h"
#include "io/vtk_snapshot_observer.h"
#include "io/vtk_writer.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

int main()
{
	// Material parameters (shear & bulk moduli; equivalent to E=1e6, nu=0.3).
	const double mu  = 3.846e5;
	const double k   = 8.333e5;
	const double rho = 1000.0;
	auto material = std::make_shared<NeoHookean>(mu, k);

	// Unit square: nodes (0,0), (1,0), (1,1), (0,1).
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

	// Target longitudinal stretch, lateral stretch held at 1 (confined).
	const double lambda1 = 1.5;

	// Time stepping: all DOFs are kinematically prescribed here, so CFL is
	// not a concern — the choice below only sets how finely the ramp is
	// traced between t = 0 and tEnd.
	const double dt = 1.0e-3;
	const int nSteps = 1000;
	const double tEnd = nSteps * dt;

	// Linear displacement ramp delivering lambda_1 at t = tEnd; lateral DOFs
	// are simply fixed (u_y = 0) so lambda_2 stays 1.
	const double vPullX = (lambda1 - 1.0) / tEnd;

	BoundaryConditions bcs;
	// Fix left-face x: n0.x (dof 0), n3.x (dof 6).
	bcs.fixedDofs.push_back(0);
	bcs.fixedDofs.push_back(6);
	// Fix bottom-face y: n0.y (dof 1), n1.y (dof 3).
	bcs.fixedDofs.push_back(1);
	bcs.fixedDofs.push_back(3);
	// Prescribe right-face x: n1.x (dof 2), n2.x (dof 4).
	auto dispX = [vPullX](double t) { return vPullX * t; };
	bcs.prescribedDisp.push_back({2, dispX});
	bcs.prescribedDisp.push_back({4, dispX});
	// Confine top-face y: n2.y (dof 5), n3.y (dof 7) stay at 0.
	bcs.fixedDofs.push_back(5);
	bcs.fixedDofs.push_back(7);

	TimeStepping ts;
	ts.dt = dt;
	ts.tEnd = tEnd;

	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

	VtkWriter writer("output/uniaxial_2d", "uniaxial_2d");
	solver.addObserver(std::make_shared<VtkSnapshotObserver>(
		std::move(writer), /*everyNSteps=*/50));
	solver.run();

	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);

	// Longitudinal nominal stress from the right-face reaction
	// (A_ref = L_y * thickness = 1 in plane strain).
	double Pk1st11_sim = fInt(2) + fInt(4);
	// Lateral nominal stress from the top-face reaction. With confined
	// lateral this is NOT zero — it matches the analytical Pk1st_22.
	double Pk1st22_sim = fInt(5) + fInt(7);

	// Analytical stress for F = diag(lambda_1, 1, 1).
	const double L = lambda1;
	const double L2 = L * L;
	const double Pk2nd11 = (2.0 * mu / 3.0) * std::pow(L, -8.0 / 3.0) * (L2 - 1.0)
	                    + (k / 10.0) * (std::pow(L, 3.0) - std::pow(L, -7.0));
	const double Pk1st11_analytical = L * Pk2nd11;

	const double Pk2nd22 = -(mu / 3.0) * std::pow(L, -2.0 / 3.0) * (L2 - 1.0)
	                    + (k / 10.0) * (std::pow(L, 5.0) - std::pow(L, -5.0));
	const double Pk1st22_analytical = Pk2nd22;  // F_22 = 1

	double relError11 = std::abs(Pk1st11_sim - Pk1st11_analytical)
	                  / std::abs(Pk1st11_analytical);
	double relError22 = std::abs(Pk1st22_sim - Pk1st22_analytical)
	                  / std::abs(Pk1st22_analytical);

	std::printf("=== test_uniaxial_2d (plane-strain, lateral-confined) ===\n");
	std::printf("  lambda_1           = %.4f\n", lambda1);
	std::printf("  Pk1st_11 analyt.   = %.6e\n", Pk1st11_analytical);
	std::printf("  Pk1st_11 simulated = %.6e\n", Pk1st11_sim);
	std::printf("  Pk1st_22 analyt.   = %.6e\n", Pk1st22_analytical);
	std::printf("  Pk1st_22 simulated = %.6e\n", Pk1st22_sim);
	std::printf("  rel error Pk1st_11 = %.3e\n", relError11);
	std::printf("  rel error Pk1st_22 = %.3e\n", relError22);

	const double tol = 1.0e-6;
	if (relError11 > tol) {
		std::printf("FAIL: longitudinal stress error %.3e exceeds %.1e\n",
			relError11, tol);
		return EXIT_FAILURE;
	}
	if (relError22 > tol) {
		std::printf("FAIL: lateral stress error %.3e exceeds %.1e\n",
			relError22, tol);
		return EXIT_FAILURE;
	}
	std::printf("PASS\n");
	return EXIT_SUCCESS;
}
