// Irons patch test (2D, plane strain, Quad4).
//
// Setup: an intentionally distorted mesh of 4 quads forming a unit square.
// Corner nodes are on the unit square; edge midpoints and the interior node
// are perturbed off the regular grid, producing 4 non-rectangular Quad4s.
//
// A purely linear displacement field u = A X (nonsymmetric A) is imposed at
// every node. Under this field, the deformation gradient is constant
// F = I + A everywhere, so the stress from any hyperelastic material is
// identical at every Gauss point across all elements.
//
// Patch test assertion: for a uniform stress field the internal force
// vanishes at every interior node (strong-form equilibrium with b = 0,
// integrated weakly). Here the only interior node is #4 (centre of the
// 3x3 node grid); its two DOFs must satisfy f_int ~= 0 at machine precision.
//
// This probes the correctness of:
//   - reference-config Jacobian J_e and its inverse,
//   - dN/dX transformation (Wriggers 4.10),
//   - F construction from j_e J_e^{-1},
//   - B_L assembly (F factor on dN/dX),
//   - full 2x2 Gauss integration (no hourglass; k_hg = 0).
//
// If ANY of these has a bug that breaks the ability to represent a linear
// field exactly, the interior residual becomes non-trivial.

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

#include <Eigen/Dense>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/quad4.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"

int main()
{
	const double mu  = 3.846e5;   // nu = 0.3, E = 1e6 equivalent
	const double k   = 8.333e5;
	const double rho = 1000.0;
	auto material = std::make_shared<NeoHookean>(mu, k);

	// Distorted 3x3 node grid. Corners on the unit square; mid-edge and
	// interior nodes perturbed to produce irregular quads.
	//
	//   6 ---- 7 ---- 8        (y = 1 corners; y ~ 0.97 mid)
	//   |  Q2  |  Q3  |
	//   3 ---- 4 ---- 5
	//   |  Q0  |  Q1  |
	//   0 ---- 1 ---- 2        (y = 0 corners; y ~ 0.03 mid)
	VectorXd X0(18);
	X0 << 0.00, 0.00,   // 0  corner
	      0.55, 0.03,   // 1  mid-edge, shifted right/up
	      1.00, 0.00,   // 2  corner
	      0.02, 0.48,   // 3  mid-edge, shifted right/down
	      0.58, 0.53,   // 4  INTERIOR (shifted)
	      0.95, 0.55,   // 5  mid-edge, shifted left/up
	      0.00, 1.00,   // 6  corner
	      0.45, 0.97,   // 7  mid-edge, shifted left/down
	      1.00, 1.00;   // 8  corner

	// Quad4 nodes are CCW from parent-space lower-left.
	auto makeQuad = [](int n0, int n1, int n2, int n3) {
		return std::make_unique<Quad4>(
			std::array<int, 4>{n0, n1, n2, n3},
			quadratureQuad2x2());  // full integration, no hourglass
	};

	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(makeQuad(0, 1, 4, 3));  // Q0 bottom-left
	elements.push_back(makeQuad(1, 2, 5, 4));  // Q1 bottom-right
	elements.push_back(makeQuad(3, 4, 7, 6));  // Q2 top-left
	elements.push_back(makeQuad(4, 5, 8, 7));  // Q3 top-right

	Mesh mesh(/*dim=*/2, X0, std::move(elements), material, rho);

	// Linear displacement field u = A X. A is asymmetric to avoid any
	// accidental simplification (symmetric A would give a rotation-free
	// pure stretch; we want arbitrary F = I + A).
	Eigen::Matrix2d A;
	A <<  0.10,  0.02,
	     -0.03,  0.08;

	VectorXd& u = mesh.u();
	for (int n = 0; n < 9; ++n) {
		double Xn = X0(2 * n + 0);
		double Yn = X0(2 * n + 1);
		u(2 * n + 0) = A(0, 0) * Xn + A(0, 1) * Yn;
		u(2 * n + 1) = A(1, 0) * Xn + A(1, 1) * Yn;
	}

	// Assemble the internal force with the prescribed u.
	SerialAssembler assembler;
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);

	// Patch test: f_int at every interior DOF must be ~0.
	const int interiorNode = 4;
	const double fx = fInt(2 * interiorNode + 0);
	const double fy = fInt(2 * interiorNode + 1);

	// Stress magnitude for this deformation:
	//   |F - I| ~ 0.1, stress ~ E * strain ~ 1e5,
	//   f_int terms ~ 1e5, cancellation residual ~ 1e-10 under double.
	const double absTol = 1.0e-7;

	std::printf("=== test_patch_2d ===\n\n");
	std::printf("Prescribed u = A X, A = [[%.2f %.2f], [%.2f %.2f]]\n",
		A(0, 0), A(0, 1), A(1, 0), A(1, 1));
	std::printf("Interior node %d residual: f_int = (%.3e, %.3e)\n",
		interiorNode, fx, fy);
	std::printf("Tolerance: %.1e\n\n", absTol);

	bool pass = std::abs(fx) < absTol && std::abs(fy) < absTol;
	std::printf("%s\n", pass ? "PASS" : "FAIL");
	return pass ? EXIT_SUCCESS : EXIT_FAILURE;
}
