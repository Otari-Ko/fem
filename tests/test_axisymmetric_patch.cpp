// Axisymmetric patch test (Quad4 in the (r, z) meridional plane).
//
// Setup: a 3x3 node grid covering an annular slab  r in [0.5, 1.5],
// z in [0, 1]. Non-corner nodes are perturbed off the regular grid so that
// the 4 Quad4 cells are irregular. The uniform-scaling displacement field
//
//   u_r = (lambda - 1) * X_r,      u_z = 0
//
// is applied at every node, including interior. This produces the spatially
// uniform deformation gradient F = diag(lambda, 1, lambda) everywhere (the
// hoop stretch F_33 = x_r / X_r evaluates to lambda at every Gauss point).
//
// The resulting stress is uniform, so the discretised residual must vanish
// at every interior node. For a 3x3 grid the only interior node is #4;
// its two DOFs (radial and axial) are checked against zero at machine
// precision.
//
// This probes the axisymmetric path of Quad4: hoop stretch F_33,
// 4-row B_L (with the hoop row), 4-component Voigt stress, and the
// 2*pi*r integration factor.

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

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

	// 3x3 nodes on r in [0.5, 1.5], z in [0, 1], with non-corner nodes
	// perturbed. Corners kept exact to preserve the domain boundary.
	//
	//   node layout (row-major, r along i, z along j):
	//     6 -- 7 -- 8        (z = 1 corners)
	//     3 -- 4 -- 5
	//     0 -- 1 -- 2        (z = 0 corners)
	VectorXd X0(18);
	X0 << 0.50, 0.00,   // 0  corner
	      1.03, 0.04,   // 1  mid-edge perturbed
	      1.50, 0.00,   // 2  corner
	      0.53, 0.48,   // 3  mid-edge perturbed
	      1.05, 0.52,   // 4  INTERIOR perturbed
	      1.47, 0.55,   // 5  mid-edge perturbed
	      0.50, 1.00,   // 6  corner
	      0.98, 0.97,   // 7  mid-edge perturbed
	      1.50, 1.00;   // 8  corner

	auto makeQuad = [](int n0, int n1, int n2, int n3) {
		return std::make_unique<Quad4>(
			std::array<int, 4>{n0, n1, n2, n3},
			quadratureQuad2x2(),
			ProblemType::Axisymmetric);
	};

	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(makeQuad(0, 1, 4, 3));
	elements.push_back(makeQuad(1, 2, 5, 4));
	elements.push_back(makeQuad(3, 4, 7, 6));
	elements.push_back(makeQuad(4, 5, 8, 7));

	Mesh mesh(/*dim=*/2, X0, std::move(elements), material, rho);

	// Uniform radial stretch: u_r = (lambda - 1) X_r, u_z = 0.
	// Yields F_rr = lambda, F_zz = 1, F_33 = x_r/X_r = lambda at every GP.
	const double lambda = 1.10;
	VectorXd& u_vec = mesh.u();
	for (int n = 0; n < 9; ++n) {
		double Xr = X0(2 * n + 0);
		u_vec(2 * n + 0) = (lambda - 1.0) * Xr;
		u_vec(2 * n + 1) = 0.0;
	}

	SerialAssembler assembler;
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);

	// Interior node: index 4. Check both DOFs against zero.
	const int interiorNode = 4;
	const double fr = fInt(2 * interiorNode + 0);
	const double fz = fInt(2 * interiorNode + 1);

	// Force magnitude scales with (2*pi*r) * detJ * stress, where stress
	// ~ 1e5 and the integration volume ~ a few. Cancellation residual
	// bounded around 1e-10 in double precision; 1e-7 is safe.
	const double absTol = 1.0e-7;

	std::printf("=== test_axisymmetric_patch ===\n\n");
	std::printf("Uniform radial stretch lambda = %.3f\n", lambda);
	std::printf("Interior node %d residual: f_int = (%.3e, %.3e)\n",
		interiorNode, fr, fz);
	std::printf("Tolerance: %.1e\n\n", absTol);

	bool pass = std::abs(fr) < absTol && std::abs(fz) < absTol;
	std::printf("%s\n", pass ? "PASS" : "FAIL");
	return pass ? EXIT_SUCCESS : EXIT_FAILURE;
}
