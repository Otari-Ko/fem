// PlaneStress test (Quad4 + iso-vol Neo-Hookean).
//
// Setup: unit square element, PlaneStress kinematic assumption. We
// prescribe the entire in-plane motion: right face stretched to lambda_1,
// top face confined to lambda_2 = 1. The out-of-plane F_33 is then found
// by the PlaneStress Newton iteration inside Quad4::computeInternalForce
// so that Pk2nd_33 = 0 (= sigma_33 = 0 for diagonal F).
//
// There is no closed-form expression for F_33 with the iso-vol split +
// Hartmann-Neff volumetric potential, so this test runs its own
// independent Newton (on the material object directly) as a reference:
//   find F_33 s.t. Pk2nd_33( diag(lambda_1, 1, F_33) ) = 0.
// The simulation's right-face reaction must match the analytical Pk1st_11
// evaluated at that F_33.
//
// Verifications:
//   (1) Longitudinal Pk1st_11 from the right-face reaction matches the
//       analytical value at F = diag(lambda_1, 1, F_33_ref).
//   (2) Lateral Pk1st_22 from the top-face reaction matches the analytical
//       value Pk2nd_22(F_ref) (note: NOT zero — lateral is confined).

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/quad4.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"

namespace {

// Reference Newton on the material: solve Pk2nd_33(F) = 0 for F_33 given
// lambda_1 and lambda_2 = 1. Same idempotent material calls as Quad4's
// internal PlaneStress loop, but independent of the FEM machinery.
double solveF33(NeoHookean& mat, double lambda1, double lambda2)
{
	MaterialState dummy;
	Matrix3d F = Matrix3d::Identity();
	F(0, 0) = lambda1;
	F(1, 1) = lambda2;
	double F33 = 1.0;
	constexpr double h = 1e-6;
	for (int it = 0; it < 50; ++it) {
		F(2, 2) = F33;
		double res = mat.computeStressPk2ndProbe(F, dummy)(2, 2);
		if (std::abs(res) < 1e-12) break;
		F(2, 2) = F33 + h;
		double rPlus = mat.computeStressPk2ndProbe(F, dummy)(2, 2);
		F(2, 2) = F33 - h;
		double rMinus = mat.computeStressPk2ndProbe(F, dummy)(2, 2);
		double deriv = (rPlus - rMinus) / (2.0 * h);
		F33 -= res / deriv;
	}
	return F33;
}

} // namespace

int main()
{
	const double mu  = 3.846e5;   // nu = 0.3, E = 1e6 equivalent
	const double k   = 8.333e5;
	const double rho = 1000.0;
	auto material = std::make_shared<NeoHookean>(mu, k);

	const double lambda1 = 1.2;
	const double lambda2 = 1.0;   // confined lateral
	const double F33_ref = solveF33(*material, lambda1, lambda2);

	// Reference stress at the converged F.
	MaterialState dummy;
	Matrix3d Fref = Matrix3d::Identity();
	Fref(0, 0) = lambda1;
	Fref(1, 1) = lambda2;
	Fref(2, 2) = F33_ref;
	Matrix3d Pk2ndRef = material->computeStressPk2ndProbe(Fref, dummy);
	const double Pk1st11_ref = lambda1 * Pk2ndRef(0, 0);
	const double Pk1st22_ref = lambda2 * Pk2ndRef(1, 1);

	// Unit-square Quad4 with 2x2 integration, PlaneStress.
	VectorXd X0(8);
	X0 << 0.0, 0.0,
	      1.0, 0.0,
	      1.0, 1.0,
	      0.0, 1.0;

	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(std::make_unique<Quad4>(
		std::array<int, 4>{0, 1, 2, 3},
		quadratureQuad2x2(),
		ProblemType::PlaneStress));

	Mesh mesh(/*dim=*/2, X0, std::move(elements), material, rho);

	// Directly set the affine in-plane displacement consistent with
	// F = diag(lambda1, 1, *) — the solver is not invoked here because
	// PlaneStress Newton runs inside computeInternalForce regardless.
	VectorXd& u_vec = mesh.u();
	for (int n = 0; n < 4; ++n) {
		double Xn = X0(2 * n + 0);
		double Yn = X0(2 * n + 1);
		u_vec(2 * n + 0) = (lambda1 - 1.0) * Xn;
		u_vec(2 * n + 1) = (lambda2 - 1.0) * Yn;
	}

	SerialAssembler assembler;
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);

	// Right-face nodes: 1 and 2. Sum of f_int_x = Pk1st_11 * L_y = Pk1st_11.
	// Top-face nodes:   2 and 3. Sum of f_int_y = Pk1st_22 * L_x = Pk1st_22.
	const double Pk1st11_sim = fInt(2 * 1 + 0) + fInt(2 * 2 + 0);
	const double Pk1st22_sim = fInt(2 * 2 + 1) + fInt(2 * 3 + 1);

	const double relErr11 = std::abs(Pk1st11_sim - Pk1st11_ref)
	                      / std::abs(Pk1st11_ref);
	const double relErr22 = std::abs(Pk1st22_sim - Pk1st22_ref)
	                      / std::abs(Pk1st22_ref);

	std::printf("=== test_planestress_2d (iso-vol NeoHookean) ===\n\n");
	std::printf("lambda_1 = %.4f,  F_33 (ref Newton) = %.6f\n", lambda1, F33_ref);
	std::printf("Pk1st_11 ref / sim  = %.6e / %.6e   rel err = %.3e\n",
		Pk1st11_ref, Pk1st11_sim, relErr11);
	std::printf("Pk1st_22 ref / sim  = %.6e / %.6e   rel err = %.3e\n",
		Pk1st22_ref, Pk1st22_sim, relErr22);

	const double tol = 1.0e-6;
	bool pass = relErr11 < tol && relErr22 < tol;
	std::printf("\n%s\n", pass ? "PASS" : "FAIL");
	return pass ? EXIT_SUCCESS : EXIT_FAILURE;
}
