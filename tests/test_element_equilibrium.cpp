// Element-level self-equilibrium tests.
//
// For a single element, the internal force vector returned by
// computeInternalForce must satisfy two discrete conservation laws:
//
//   (1) Linear momentum:   sum_I  f_int^I        = 0
//       Guaranteed by partition of unity: sum_I dN_I/dX = 0 pointwise.
//
//   (2) Angular momentum:  sum_I  x^I x f_int^I  = 0
//       Equivalent to symmetry of the Cauchy stress (or equivalently
//       Pk2nd after push-forward). Holds for any well-posed stress measure
//       regardless of the deformation.
//
// Both invariants must hold for arbitrary non-affine nodal displacements,
// not only for uniform deformations, since they rest on pointwise identities
// of the shape functions and stress tensor, not on any uniformity assumption.

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>

#include <Eigen/Dense>

#include "core/types.h"
#include "element/hex8.h"
#include "element/quad4.h"
#include "material/neo_hookean.h"
#include "quadrature/quadrature_rules.h"

namespace {

struct Failures {
	int count = 0;

	void check(const char* name, double err, double tol)
	{
		if (err > tol) {
			std::printf("  FAIL: %-44s err %.3e > tol %.1e\n", name, err, tol);
			++count;
		} else {
			std::printf("  ok:   %-44s err %.3e\n", name, err);
		}
	}
};

void testQuad4(Failures& f)
{
	std::printf("Quad4 (2D, plane strain, 2x2 integration):\n");

	// Material with realistic engineering parameters; exact values don't
	// matter for the invariants — only that stress is non-trivial.
	const double mu = 3.846e5;   // nu = 0.3, E = 1e6 equivalent
	const double k  = 8.333e5;
	auto material = std::make_shared<NeoHookean>(mu, k);

	// Unit square with VTK ordering.
	VectorXd X0(8);
	X0 << 0.0, 0.0,
	      1.0, 0.0,
	      1.0, 1.0,
	      0.0, 1.0;

	// Arbitrary non-affine nodal displacements — not reducible to any single F.
	// Magnitudes ~0.1-0.2 so the element sees large but finite deformation.
	VectorXd u(8);
	u <<  0.03, -0.02,   // node 0
	      0.12,  0.01,   // node 1
	      0.08,  0.18,   // node 2
	     -0.01,  0.15;   // node 3

	// Full 2x2 integration — each GP sees a different F, stress is non-uniform.
	Quad4 elem(std::array<int, 4>{0, 1, 2, 3}, quadratureQuad2x2());
	// Material + reference cache are normally set by the Mesh constructor;
	// this test instantiates the element directly so we wire them by hand.
	elem.setMaterial(material);
	elem.initializeReferenceCache(X0);

	VectorXd fInt;
	elem.computeInternalForce(X0, u, 0.0, fInt);

	// --- Linear momentum: sum of forces over all 4 nodes. ---
	double sumFx = 0.0, sumFy = 0.0;
	for (int I = 0; I < 4; ++I) {
		sumFx += fInt(2 * I + 0);
		sumFy += fInt(2 * I + 1);
	}

	// --- Angular momentum: scalar moment about origin. ---
	// M_z = sum (x1 * f2 - x2 * f1), with x^I = X^I + u^I.
	double sumMz = 0.0;
	for (int I = 0; I < 4; ++I) {
		double x1 = X0(2 * I + 0) + u(2 * I + 0);
		double x2 = X0(2 * I + 1) + u(2 * I + 1);
		double fx = fInt(2 * I + 0);
		double fy = fInt(2 * I + 1);
		sumMz += x1 * fy - x2 * fx;
	}

	// Stress magnitude ~ E * strain ~ 1e5; nodal force ~ 1e5; machine
	// precision gives absolute cancellation error around 1e-11. 1e-8 is safe.
	const double absTol = 1.0e-8;
	f.check("Quad4 sum fx = 0",         std::abs(sumFx), absTol);
	f.check("Quad4 sum fy = 0",         std::abs(sumFy), absTol);
	f.check("Quad4 sum moment_z = 0",   std::abs(sumMz), absTol);
}

void testHex8(Failures& f)
{
	std::printf("\nHex8 (3D, 2x2x2 integration):\n");

	const double mu = 3.846e5;   // nu = 0.3, E = 1e6 equivalent
	const double k  = 8.333e5;
	auto material = std::make_shared<NeoHookean>(mu, k);

	// Unit cube with VTK Hex8 ordering.
	VectorXd X0(24);
	X0 << 0, 0, 0,  1, 0, 0,  1, 1, 0,  0, 1, 0,
	      0, 0, 1,  1, 0, 1,  1, 1, 1,  0, 1, 1;

	// Arbitrary non-affine displacements.
	VectorXd u(24);
	u <<  0.01, -0.02,  0.03,   // node 0
	      0.10,  0.01, -0.02,   // node 1
	      0.09,  0.15,  0.04,   // node 2
	     -0.02,  0.13, -0.01,   // node 3
	      0.02, -0.01,  0.11,   // node 4
	      0.08,  0.03,  0.13,   // node 5
	      0.12,  0.14,  0.15,   // node 6
	      0.01,  0.10,  0.14;   // node 7

	Hex8 elem(std::array<int, 8>{0, 1, 2, 3, 4, 5, 6, 7},
		quadratureHex2x2x2());
	elem.setMaterial(material);
	elem.initializeReferenceCache(X0);

	VectorXd fInt;
	elem.computeInternalForce(X0, u, 0.0, fInt);

	// --- Linear momentum. ---
	double sumFx = 0.0, sumFy = 0.0, sumFz = 0.0;
	for (int I = 0; I < 8; ++I) {
		sumFx += fInt(3 * I + 0);
		sumFy += fInt(3 * I + 1);
		sumFz += fInt(3 * I + 2);
	}

	// --- Angular momentum: 3-vector moment about origin. ---
	//   M = sum x^I cross f_int^I
	//   M_x = sum (x2*f3 - x3*f2)
	//   M_y = sum (x3*f1 - x1*f3)
	//   M_z = sum (x1*f2 - x2*f1)
	double sumMx = 0.0, sumMy = 0.0, sumMz = 0.0;
	for (int I = 0; I < 8; ++I) {
		double x1 = X0(3 * I + 0) + u(3 * I + 0);
		double x2 = X0(3 * I + 1) + u(3 * I + 1);
		double x3 = X0(3 * I + 2) + u(3 * I + 2);
		double f1 = fInt(3 * I + 0);
		double f2 = fInt(3 * I + 1);
		double f3 = fInt(3 * I + 2);
		sumMx += x2 * f3 - x3 * f2;
		sumMy += x3 * f1 - x1 * f3;
		sumMz += x1 * f2 - x2 * f1;
	}

	const double absTol = 1.0e-8;
	f.check("Hex8 sum fx = 0",         std::abs(sumFx), absTol);
	f.check("Hex8 sum fy = 0",         std::abs(sumFy), absTol);
	f.check("Hex8 sum fz = 0",         std::abs(sumFz), absTol);
	f.check("Hex8 sum moment_x = 0",   std::abs(sumMx), absTol);
	f.check("Hex8 sum moment_y = 0",   std::abs(sumMy), absTol);
	f.check("Hex8 sum moment_z = 0",   std::abs(sumMz), absTol);
}

} // namespace

int main()
{
	std::printf("=== test_element_equilibrium ===\n\n");
	Failures f;
	testQuad4(f);
	testHex8(f);
	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
