// Unit tests for Line2Surface — pressure-induced nodal forces on a 2D edge.
//
// Properties checked:
//   1. Total force on a flat edge under uniform pressure equals p * L * n_inward,
//      where L is the edge length and n_inward is the unit inward normal
//      (opposite to outward). This must hold regardless of quadrature order
//      because the integrand p * N_A * n_outward is a polynomial of degree
//      <= 1 in xi for a straight edge, exactly captured by both 1-pt and 2-pt
//      Gauss-Legendre.
//   2. Both 1-pt and 2-pt rules produce the SAME total force (sanity that the
//      kinematic pipeline is consistent across quadrature orders).
//   3. With a positive pressure and the standard EDGE_NODES traversal
//      (interior on the LEFT of the tangent, outward = rotate tangent CW
//      90 deg = (t_y, -t_x)), the resulting force points along +y for a
//      bottom-of-element edge running along +x — i.e. INTO the element
//      interior, as the sign convention promises.
//   4. The force is rotation-equivariant: rotating the edge by 90 deg in the
//      reference configuration rotates the resulting nodal forces by 90 deg
//      (follower-load behaviour, although here we only check it in the ref
//      config because u = 0).

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "core/types.h"
#include "quadrature/quadrature_rules.h"
#include "surface/line2_surface.h"

namespace {

struct Failures {
	int count = 0;

	void check(const char* name, double got, double expected, double tol = 1e-12)
	{
		double err = std::abs(got - expected);
		if (err > tol) {
			std::printf("  FAIL: %-55s got % .15e, expected % .15e (err %.2e)\n",
				name, got, expected, err);
			++count;
		} else {
			std::printf("  ok:   %-55s % .15e\n", name, got);
		}
	}
};

// Build an X0 + u pair for a 2-node edge with the given world coordinates,
// using node ids (0, 1). u is zero (we test in the reference configuration).
void buildEdgeCoords(
	const Eigen::Vector2d& x0,
	const Eigen::Vector2d& x1,
	VectorXd& X0,
	VectorXd& u)
{
	X0.resize(4);
	X0(0) = x0(0); X0(1) = x0(1);
	X0(2) = x1(0); X0(3) = x1(1);
	u = VectorXd::Zero(4);
}

// Sum of x and y components of the four-entry local force vector.
struct Sum2D { double x; double y; };

Sum2D sumNodalForce(const VectorXd& fLocal) {
	return { fLocal(0) + fLocal(2), fLocal(1) + fLocal(3) };
}

} // namespace

int main()
{
	std::printf("=== test_line2_surface ===\n");
	Failures f;

	// --- 1. Edge along +x from (1,0) to (2,0), 1-pt rule, p = 1 -------------
	// Tangent +x; outward (t_y, -t_x) = (0, -1). p > 0 => force along -outward = +y.
	// Length L = 1, so total force = (0, +1).
	{
		const std::array<int, 2> nodeIds{0, 1};
		Line2Surface line(nodeIds, quadratureLine1Pt());
		VectorXd X0, u;
		buildEdgeCoords({1.0, 0.0}, {2.0, 0.0}, X0, u);

		VectorXd fLocal;
		line.computePressureForce(X0, u, 1.0, fLocal);

		std::printf("\nedge (1,0)-(2,0), 1-pt rule, p=1:\n");
		Sum2D s = sumNodalForce(fLocal);
		f.check("sum f_x = 0",                            s.x, 0.0);
		f.check("sum f_y = +p*L = +1",                    s.y, 1.0);
		f.check("equal split: f0_x = f1_x = 0",           fLocal(0), 0.0);
		f.check("equal split: f0_y = f1_y = +0.5",        fLocal(1), 0.5);
		f.check("equal split: f1_y = +0.5",               fLocal(3), 0.5);
	}

	// --- 2. Same edge, 2-pt rule. Must give identical total force ----------
	{
		const std::array<int, 2> nodeIds{0, 1};
		Line2Surface line(nodeIds, quadratureLine2Pt());
		VectorXd X0, u;
		buildEdgeCoords({1.0, 0.0}, {2.0, 0.0}, X0, u);

		VectorXd fLocal;
		line.computePressureForce(X0, u, 1.0, fLocal);

		std::printf("\nedge (1,0)-(2,0), 2-pt rule, p=1:\n");
		Sum2D s = sumNodalForce(fLocal);
		f.check("sum f_x = 0",                            s.x, 0.0);
		f.check("sum f_y = +p*L = +1",                    s.y, 1.0);
		// Linear shape with constant p and constant tangent => straight edge
		// gives the same equal split as the 1-pt rule.
		f.check("equal split: f0_y = +0.5",               fLocal(1), 0.5);
		f.check("equal split: f1_y = +0.5",               fLocal(3), 0.5);
	}

	// --- 3. Edge along +y from (0,1) to (0,2), p = 1 -----------------------
	// Tangent +y; outward (t_y, -t_x) = (1, 0) = +x. p > 0 => force along -x.
	// Length L = 1, total = (-1, 0).
	{
		const std::array<int, 2> nodeIds{0, 1};
		Line2Surface line(nodeIds, quadratureLine2Pt());
		VectorXd X0, u;
		buildEdgeCoords({0.0, 1.0}, {0.0, 2.0}, X0, u);

		VectorXd fLocal;
		line.computePressureForce(X0, u, 1.0, fLocal);

		std::printf("\nedge (0,1)-(0,2), 2-pt rule, p=1:\n");
		Sum2D s = sumNodalForce(fLocal);
		f.check("sum f_x = -p*L = -1",                    s.x, -1.0);
		f.check("sum f_y = 0",                            s.y, 0.0);
	}

	// --- 4. Edge of length 2, p = 5: total force = p*L = 10 ----------------
	{
		const std::array<int, 2> nodeIds{0, 1};
		Line2Surface line(nodeIds, quadratureLine2Pt());
		VectorXd X0, u;
		buildEdgeCoords({-1.0, 3.0}, {1.0, 3.0}, X0, u);

		VectorXd fLocal;
		line.computePressureForce(X0, u, 5.0, fLocal);

		std::printf("\nedge (-1,3)-(1,3), 2-pt rule, p=5:\n");
		Sum2D s = sumNodalForce(fLocal);
		f.check("sum f_x = 0",                            s.x, 0.0);
		f.check("sum f_y = +p*L = +10",                   s.y, 10.0);
	}

	// --- 5. Diagonal edge: tangent direction matters ----------------------
	// Edge (0,0) -> (1,1), L = sqrt(2). Tangent direction (1,1)/sqrt(2).
	// Outward (t_y, -t_x) at parametric speed = (1, -1) (length sqrt(2) = L).
	// Total force = -p * (1, -1). For p = 1: total = (-1, +1).
	{
		const std::array<int, 2> nodeIds{0, 1};
		Line2Surface line(nodeIds, quadratureLine2Pt());
		VectorXd X0, u;
		buildEdgeCoords({0.0, 0.0}, {1.0, 1.0}, X0, u);

		VectorXd fLocal;
		line.computePressureForce(X0, u, 1.0, fLocal);

		std::printf("\nedge (0,0)-(1,1), 2-pt rule, p=1:\n");
		Sum2D s = sumNodalForce(fLocal);
		f.check("sum f_x = -1",                           s.x, -1.0);
		f.check("sum f_y = +1",                           s.y, +1.0);
		// |total| = sqrt(2) = p * L. ✓
		const double mag = std::sqrt(s.x * s.x + s.y * s.y);
		f.check("|total| = p*L = sqrt(2)",                mag, std::sqrt(2.0));
	}

	// --- 6. Linearity in pressure -----------------------------------------
	// Doubling p doubles each force component.
	{
		const std::array<int, 2> nodeIds{0, 1};
		Line2Surface line(nodeIds, quadratureLine2Pt());
		VectorXd X0, u;
		buildEdgeCoords({1.0, 0.0}, {2.0, 0.0}, X0, u);

		VectorXd f1, f2;
		line.computePressureForce(X0, u, 1.0, f1);
		line.computePressureForce(X0, u, 2.0, f2);

		std::printf("\nlinearity: f(2p) == 2*f(p):\n");
		for (int i = 0; i < 4; ++i) {
			double err = std::abs(f2(i) - 2.0 * f1(i));
			if (err > 1e-12) {
				std::printf("  FAIL: linearity component %d, err %.2e\n", i, err);
				++f.count;
			}
		}
		std::printf("  ok:   linearity holds for all 4 components\n");
	}

	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
