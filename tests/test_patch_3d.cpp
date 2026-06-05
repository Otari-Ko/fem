// Irons patch test (3D, Hex8).
//
// Analogous to test_patch_2d, but on a 3x3x3 node grid forming 8 Hex8 cells.
// Corner nodes sit on the unit cube; mid-face / mid-edge / interior nodes
// are perturbed off the regular grid, producing irregular hexahedra.
//
// Under the prescribed linear field u = A X, the deformation gradient is
// constant F = I + A everywhere, so stress is constant at every Gauss point
// across all elements. The patch test verifies that the internal force
// vanishes at the only interior node (#13 in row-major), which is
// equivalent to asserting that the discretisation reproduces constant
// stress exactly on arbitrary hex geometry.

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

#include <Eigen/Dense>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/hex8.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"

int main()
{
	const double mu  = 3.846e5;   // nu = 0.3, E = 1e6 equivalent
	const double k   = 8.333e5;
	const double rho = 1000.0;
	auto material = std::make_shared<NeoHookean>(mu, k);

	// 3x3x3 = 27 nodes in row-major (i + 3*j + 9*k).
	// Start with a regular lattice on [0,1]^3 at spacing 0.5, then perturb
	// every non-corner node by a small pseudo-random offset to distort the
	// hexes without inverting Jacobians.
	VectorXd X0(81);
	auto nid = [](int i, int j, int k) { return i + 3 * j + 9 * k; };

	for (int k = 0; k < 3; ++k) {
		for (int j = 0; j < 3; ++j) {
			for (int i = 0; i < 3; ++i) {
				double x = 0.5 * i;
				double y = 0.5 * j;
				double z = 0.5 * k;

				// Corners (i,j,k all 0 or 2): keep exact.
				const bool corner =
					(i == 0 || i == 2) &&
					(j == 0 || j == 2) &&
					(k == 0 || k == 2);

				if (!corner) {
					// Deterministic small perturbation based on (i,j,k).
					double p = 0.07;
					double s1 = ((i + 2 * j + 3 * k) % 5) / 4.0 - 0.5;  // [-.5,.5]
					double s2 = ((2 * i + j + k) % 5)     / 4.0 - 0.5;
					double s3 = ((i + j + 2 * k) % 5)     / 4.0 - 0.5;
					x += p * s1;
					y += p * s2;
					z += p * s3;
				}

				int n = nid(i, j, k);
				X0(3 * n + 0) = x;
				X0(3 * n + 1) = y;
				X0(3 * n + 2) = z;
			}
		}
	}

	// 8 Hex8 cells, VTK node ordering (bottom face CCW then top face CCW).
	auto makeHex = [](int n0, int n1, int n2, int n3,
	                  int n4, int n5, int n6, int n7) {
		return std::make_unique<Hex8>(
			std::array<int, 8>{n0, n1, n2, n3, n4, n5, n6, n7},
			quadratureHex2x2x2());
	};

	std::vector<std::unique_ptr<Element>> elements;
	for (int k = 0; k < 2; ++k) {
		for (int j = 0; j < 2; ++j) {
			for (int i = 0; i < 2; ++i) {
				elements.push_back(makeHex(
					nid(i    , j    , k    ),
					nid(i + 1, j    , k    ),
					nid(i + 1, j + 1, k    ),
					nid(i    , j + 1, k    ),
					nid(i    , j    , k + 1),
					nid(i + 1, j    , k + 1),
					nid(i + 1, j + 1, k + 1),
					nid(i    , j + 1, k + 1)));
			}
		}
	}

	Mesh mesh(/*dim=*/3, X0, std::move(elements), material, rho);

	// Linear displacement field u = A X. Asymmetric A.
	Eigen::Matrix3d A;
	A <<  0.10,  0.02, -0.01,
	     -0.03,  0.08,  0.02,
	      0.01, -0.02,  0.06;

	VectorXd& u = mesh.u();
	for (int n = 0; n < 27; ++n) {
		double Xn = X0(3 * n + 0);
		double Yn = X0(3 * n + 1);
		double Zn = X0(3 * n + 2);
		u(3 * n + 0) = A(0, 0) * Xn + A(0, 1) * Yn + A(0, 2) * Zn;
		u(3 * n + 1) = A(1, 0) * Xn + A(1, 1) * Yn + A(1, 2) * Zn;
		u(3 * n + 2) = A(2, 0) * Xn + A(2, 1) * Yn + A(2, 2) * Zn;
	}

	SerialAssembler assembler;
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);

	// Only node 13 (i=j=k=1) is interior in a 3x3x3 grid.
	const int interiorNode = nid(1, 1, 1);
	const double fx = fInt(3 * interiorNode + 0);
	const double fy = fInt(3 * interiorNode + 1);
	const double fz = fInt(3 * interiorNode + 2);

	const double absTol = 1.0e-7;

	std::printf("=== test_patch_3d ===\n\n");
	std::printf("Interior node %d residual: f_int = (%.3e, %.3e, %.3e)\n",
		interiorNode, fx, fy, fz);
	std::printf("Tolerance: %.1e\n\n", absTol);

	bool pass = std::abs(fx) < absTol
	         && std::abs(fy) < absTol
	         && std::abs(fz) < absTol;
	std::printf("%s\n", pass ? "PASS" : "FAIL");
	return pass ? EXIT_SUCCESS : EXIT_FAILURE;
}
