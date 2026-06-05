// Unit tests for quadrature rules defined in quadrature_rules.h.
//
// Verifies two classes of properties:
//   1. Sum of weights equals the measure of the parent domain
//      (area = 4 for quad, volume = 8 for hex). This is the fundamental
//      self-consistency requirement — the rule must integrate a constant
//      exactly, which is equivalent to weights summing to the measure.
//   2. Polynomial exactness up to the rule's theoretical degree:
//        - 1-point rule: exact up to degree 1 per argument.
//        - 2x2 / 2x2x2 rule: exact up to degree 3 per argument
//          (tensor product of 1D Gauss-Legendre 2-point, which is exact
//          for polynomials up to degree 3).
//      Also the non-exactness of 2x2 for quartic integrands is confirmed
//      with its characteristic quadrature error (value 4/9 vs exact 4/5),
//      to catch regressions in the tensor-product construction.

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "core/types.h"
#include "quadrature/quadrature.h"
#include "quadrature/quadrature_rules.h"

namespace {

struct Failures {
	int count = 0;

	void check(const char* name, double got, double expected, double tol = 1.0e-13)
	{
		double err = std::abs(got - expected);
		if (err > tol) {
			std::printf("  FAIL: %-45s got % .15e, expected % .15e (err %.2e)\n",
				name, got, expected, err);
			++count;
		} else {
			std::printf("  ok:   %-45s % .15e  (err %.2e)\n", name, got, err);
		}
	}
};

} // namespace

int main()
{
	std::printf("=== test_quadrature ===\n");
	Failures f;

	// ---- 1-point rule on [-1,1]^2 ----
	{
		Quadrature q = quadratureQuad1Pt();
		std::printf("\nQuad1Pt (%zu point(s), dim=%d):\n",
			q.points.size(), q.dim);

		f.check("sum of weights = 4 (parent area)",
			integrateOnRule(q, [](const Vector3d&) { return 1.0; }),
			4.0);

		f.check("int xi = 0 (odd, center sample)",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0); }),
			0.0);

		f.check("int eta = 0 (odd, center sample)",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(1); }),
			0.0);

		f.check("int xi*eta = 0 (odd product)",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0) * xi(1); }),
			0.0);

		// 1-pt rule evaluates xi^2 at (0,0) -> 0. Exact answer is 4/3.
		// This confirms the characteristic inexactness: 1-pt is rank-deficient
		// for quadratic integrands (hence hourglass modes in Quad4 with 1 GP).
		f.check("int xi^2 = 0 (1-pt inexact; exact is 4/3)",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0) * xi(0); }),
			0.0);
	}

	// ---- 2x2 rule on [-1,1]^2 ----
	{
		Quadrature q = quadratureQuad2x2();
		std::printf("\nQuad2x2 (%zu point(s), dim=%d):\n",
			q.points.size(), q.dim);

		f.check("sum of weights = 4 (parent area)",
			integrateOnRule(q, [](const Vector3d&) { return 1.0; }),
			4.0);

		f.check("int xi = 0",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0); }),
			0.0);

		f.check("int xi^2 = 4/3 (degree 2, exact)",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0) * xi(0); }),
			4.0 / 3.0);

		f.check("int xi^2 * eta^2 = 4/9 (degree 4 total, exact)",
			integrateOnRule(q, [](const Vector3d& xi) {
				return xi(0) * xi(0) * xi(1) * xi(1);
			}),
			4.0 / 9.0);

		f.check("int xi^3 = 0 (odd)",
			integrateOnRule(q, [](const Vector3d& xi) {
				return xi(0) * xi(0) * xi(0);
			}),
			0.0);

		f.check("int xi^3 * eta = 0 (odd)",
			integrateOnRule(q, [](const Vector3d& xi) {
				return xi(0) * xi(0) * xi(0) * xi(1);
			}),
			0.0);

		// 2x2 is exact for degree <= 3 per argument. For xi^4 it returns
		// 4 * (1/sqrt(3))^4 = 4/9, while the exact integral is 4/5.
		// This is the characteristic quadrature error of 2-point Gauss-Legendre
		// on quartic integrands; verifying its value catches regressions in the
		// tensor-product construction.
		f.check("int xi^4 = 4/9 (2x2 inexact; exact is 4/5)",
			integrateOnRule(q, [](const Vector3d& xi) {
				return xi(0) * xi(0) * xi(0) * xi(0);
			}),
			4.0 / 9.0);
	}

	// ---- 1-point rule on [-1,1]^3 ----
	{
		Quadrature q = quadratureHex1Pt();
		std::printf("\nHex1Pt (%zu point(s), dim=%d):\n",
			q.points.size(), q.dim);

		f.check("sum of weights = 8 (parent volume)",
			integrateOnRule(q, [](const Vector3d&) { return 1.0; }),
			8.0);

		f.check("int xi = 0",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0); }),
			0.0);

		f.check("int xi*eta*zeta = 0",
			integrateOnRule(q, [](const Vector3d& xi) {
				return xi(0) * xi(1) * xi(2);
			}),
			0.0);
	}

	// ---- 1-point rule on [-1, 1] (1D) ----
	{
		Quadrature q = quadratureLine1Pt();
		std::printf("\nLine1Pt (%zu point(s), dim=%d):\n",
			q.points.size(), q.dim);

		f.check("sum of weights = 2 (parent length)",
			integrateOnRule(q, [](const Vector3d&) { return 1.0; }),
			2.0);

		f.check("int xi = 0 (odd, center sample)",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0); }),
			0.0);

		// 1-pt rule evaluates xi^2 at xi=0 -> 0. Exact answer is 2/3.
		f.check("int xi^2 = 0 (1-pt inexact; exact is 2/3)",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0) * xi(0); }),
			0.0);
	}

	// ---- 2-point rule on [-1, 1] (1D) ----
	{
		Quadrature q = quadratureLine2Pt();
		std::printf("\nLine2Pt (%zu point(s), dim=%d):\n",
			q.points.size(), q.dim);

		f.check("sum of weights = 2 (parent length)",
			integrateOnRule(q, [](const Vector3d&) { return 1.0; }),
			2.0);

		f.check("int xi = 0",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0); }),
			0.0);

		f.check("int xi^2 = 2/3 (degree 2, exact)",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0) * xi(0); }),
			2.0 / 3.0);

		f.check("int xi^3 = 0 (odd)",
			integrateOnRule(q, [](const Vector3d& xi) {
				return xi(0) * xi(0) * xi(0);
			}),
			0.0);

		// 2-pt is exact for degree <= 3. For xi^4 it returns 2 * (1/sqrt(3))^4 = 2/9,
		// while the exact integral is 2/5. Characteristic Gauss-Legendre error.
		f.check("int xi^4 = 2/9 (2-pt inexact; exact is 2/5)",
			integrateOnRule(q, [](const Vector3d& xi) {
				return xi(0) * xi(0) * xi(0) * xi(0);
			}),
			2.0 / 9.0);
	}

	// ---- 2x2x2 rule on [-1,1]^3 ----
	{
		Quadrature q = quadratureHex2x2x2();
		std::printf("\nHex2x2x2 (%zu point(s), dim=%d):\n",
			q.points.size(), q.dim);

		f.check("sum of weights = 8 (parent volume)",
			integrateOnRule(q, [](const Vector3d&) { return 1.0; }),
			8.0);

		f.check("int xi^2 = 8/3 (exact)",
			integrateOnRule(q, [](const Vector3d& xi) { return xi(0) * xi(0); }),
			8.0 / 3.0);

		f.check("int xi^2 * eta^2 * zeta^2 = 8/27 (exact)",
			integrateOnRule(q, [](const Vector3d& xi) {
				return xi(0) * xi(0) * xi(1) * xi(1) * xi(2) * xi(2);
			}),
			8.0 / 27.0);

		f.check("int xi^3 * eta^3 * zeta^3 = 0 (odd)",
			integrateOnRule(q, [](const Vector3d& xi) {
				return xi(0) * xi(0) * xi(0)
				     * xi(1) * xi(1) * xi(1)
				     * xi(2) * xi(2) * xi(2);
			}),
			0.0);
	}

	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
