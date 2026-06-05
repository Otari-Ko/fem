// Unit tests for Quad4Surface — pressure-induced nodal forces on a 3D face.
//
// Properties checked:
//   1. Total force on a flat face under uniform pressure equals -p * A * n_outward,
//      where A is the face area. Both 1-pt and 2x2 quadrature must give the
//      same total because the integrand on a flat face with constant pressure
//      is bilinear in (xi, eta) — exactly captured by the 1-pt rule.
//   2. The outward normal direction is determined by the FACE_NODES convention
//      (CCW when viewed from outside the parent element). For an axis-aligned
//      face at z = +1 with nodes ordered (-,-,+),(+,-,+),(+,+,+),(-,+,+),
//      the cross product phi,xi x phi,eta points in +z (outward).
//   3. Force is uniformly split among the 4 nodes for 1-pt rule (each gets
//      -p * N * n * w = -p * 0.25 * (0,0,1) * 4 = (0,0,-p) for a 2x2 face
//      with p = 1).
//   4. Linearity in pressure.
//   5. Scale invariance: doubling all coordinates of a face multiplies the
//      area by 4, so the total force scales by 4.

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "core/types.h"
#include "quadrature/quadrature_rules.h"
#include "surface/quad4_surface.h"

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

// Build X0 + u for a 4-node face with corners x0..x3, using node ids 0..3.
// u is zero (we test in the reference configuration).
void buildFaceCoords(
	const Eigen::Vector3d& x0,
	const Eigen::Vector3d& x1,
	const Eigen::Vector3d& x2,
	const Eigen::Vector3d& x3,
	VectorXd& X0,
	VectorXd& u)
{
	X0.resize(12);
	X0(0) = x0(0); X0(1) = x0(1); X0(2)  = x0(2);
	X0(3) = x1(0); X0(4) = x1(1); X0(5)  = x1(2);
	X0(6) = x2(0); X0(7) = x2(1); X0(8)  = x2(2);
	X0(9) = x3(0); X0(10)= x3(1); X0(11) = x3(2);
	u = VectorXd::Zero(12);
}

struct Sum3D { double x; double y; double z; };

Sum3D sumNodalForce(const VectorXd& fLocal) {
	return {
		fLocal(0) + fLocal(3) + fLocal(6) + fLocal(9),
		fLocal(1) + fLocal(4) + fLocal(7) + fLocal(10),
		fLocal(2) + fLocal(5) + fLocal(8) + fLocal(11)
	};
}

} // namespace

int main()
{
	std::printf("=== test_quad4_surface ===\n");
	Failures f;

	// --- 1. Top face at z = +1, area 4, p = 1 (1-pt rule) ------------------
	// Nodes (-1,-1,+1),(+1,-1,+1),(+1,+1,+1),(-1,+1,+1) traverse CCW viewed
	// from +z (outside, since "top" face). n_outward = +z.
	// Total force = -p * A * n_outward = -1 * 4 * (0,0,1) = (0,0,-4).
	{
		const std::array<int, 4> nodeIds{0, 1, 2, 3};
		Quad4Surface face(nodeIds, quadratureQuad1Pt());
		VectorXd X0, u;
		buildFaceCoords(
			{-1, -1, +1}, {+1, -1, +1}, {+1, +1, +1}, {-1, +1, +1},
			X0, u);

		VectorXd fLocal;
		face.computePressureForce(X0, u, 1.0, fLocal);

		std::printf("\nz=+1 face, 1-pt rule, p=1:\n");
		Sum3D s = sumNodalForce(fLocal);
		f.check("sum f_x = 0",                            s.x, 0.0);
		f.check("sum f_y = 0",                            s.y, 0.0);
		f.check("sum f_z = -p*A = -4",                    s.z, -4.0);
		// Equal split: each node gets f_z = -1.
		f.check("f0_z = -1",                              fLocal(2),  -1.0);
		f.check("f1_z = -1",                              fLocal(5),  -1.0);
		f.check("f2_z = -1",                              fLocal(8),  -1.0);
		f.check("f3_z = -1",                              fLocal(11), -1.0);
	}

	// --- 2. Same face, 2x2 rule. Must give identical total force ----------
	{
		const std::array<int, 4> nodeIds{0, 1, 2, 3};
		Quad4Surface face(nodeIds, quadratureQuad2x2());
		VectorXd X0, u;
		buildFaceCoords(
			{-1, -1, +1}, {+1, -1, +1}, {+1, +1, +1}, {-1, +1, +1},
			X0, u);

		VectorXd fLocal;
		face.computePressureForce(X0, u, 1.0, fLocal);

		std::printf("\nz=+1 face, 2x2 rule, p=1:\n");
		Sum3D s = sumNodalForce(fLocal);
		f.check("sum f_x = 0",                            s.x, 0.0);
		f.check("sum f_y = 0",                            s.y, 0.0);
		f.check("sum f_z = -p*A = -4",                    s.z, -4.0);
	}

	// --- 3. Bottom face (z = -1) with FACE_NODES order (CCW from outside) -
	// Outside of bottom is -z. CCW viewed from -z (looking up at xy-plane,
	// x to the right and y away): (-,-),(+,-),... Wait: viewed from -z
	// (the outside), x to the right, y AWAY from viewer (or toward, depends
	// on orientation). Standard math convention: looking from -z (below),
	// CCW means going around such that +z (which is INTO the page from this
	// viewpoint) appears via right-hand rule. The CCW order from -z is
	// (-,-),(-,+),(+,+),(+,-) — i.e. nodes (-1,-1,-1),(-1,+1,-1),(+1,+1,-1),(+1,-1,-1).
	// Cross product: phi,xi (from node 0 to node 1, i.e. (-,-,-) -> (-,+,-) = +y);
	//                phi,eta (from node 0 to node 3, i.e. (-,-,-) -> (+,-,-) = +x).
	// n_outward = phi,xi x phi,eta = +y x +x = -z. ✓ outward.
	// Total force = -p * 4 * (0,0,-1) = (0, 0, +4).
	{
		const std::array<int, 4> nodeIds{0, 1, 2, 3};
		Quad4Surface face(nodeIds, quadratureQuad1Pt());
		VectorXd X0, u;
		buildFaceCoords(
			{-1, -1, -1}, {-1, +1, -1}, {+1, +1, -1}, {+1, -1, -1},
			X0, u);

		VectorXd fLocal;
		face.computePressureForce(X0, u, 1.0, fLocal);

		std::printf("\nz=-1 face (CCW from -z), 1-pt rule, p=1:\n");
		Sum3D s = sumNodalForce(fLocal);
		f.check("sum f_x = 0",                            s.x, 0.0);
		f.check("sum f_y = 0",                            s.y, 0.0);
		f.check("sum f_z = +p*A = +4",                    s.z, +4.0);
	}

	// --- 4. Side face at x = +1 (CCW from outside = +x) -------------------
	// Looking from +x: y to the LEFT (since +x viewer faces -x), z UP.
	// CCW from +x: (+,-,-),(+,+,-),(+,+,+),(+,-,+).
	// phi,xi  (0 -> 1): +y;   phi,eta (0 -> 3): +z.
	// n_outward = +y x +z = +x. ✓
	// Total force = -p * 4 * (1,0,0) = (-4, 0, 0).
	{
		const std::array<int, 4> nodeIds{0, 1, 2, 3};
		Quad4Surface face(nodeIds, quadratureQuad1Pt());
		VectorXd X0, u;
		buildFaceCoords(
			{+1, -1, -1}, {+1, +1, -1}, {+1, +1, +1}, {+1, -1, +1},
			X0, u);

		VectorXd fLocal;
		face.computePressureForce(X0, u, 1.0, fLocal);

		std::printf("\nx=+1 face (CCW from +x), 1-pt rule, p=1:\n");
		Sum3D s = sumNodalForce(fLocal);
		f.check("sum f_x = -p*A = -4",                    s.x, -4.0);
		f.check("sum f_y = 0",                            s.y, 0.0);
		f.check("sum f_z = 0",                            s.z, 0.0);
	}

	// --- 5. Linearity in pressure -----------------------------------------
	{
		const std::array<int, 4> nodeIds{0, 1, 2, 3};
		Quad4Surface face(nodeIds, quadratureQuad2x2());
		VectorXd X0, u;
		buildFaceCoords(
			{-1, -1, +1}, {+1, -1, +1}, {+1, +1, +1}, {-1, +1, +1},
			X0, u);

		VectorXd f1, f2;
		face.computePressureForce(X0, u, 1.0, f1);
		face.computePressureForce(X0, u, 3.0, f2);

		std::printf("\nlinearity: f(3p) == 3*f(p):\n");
		bool ok = true;
		for (int i = 0; i < 12; ++i) {
			if (std::abs(f2(i) - 3.0 * f1(i)) > 1e-12) {
				std::printf("  FAIL: linearity component %d, err %.2e\n",
					i, std::abs(f2(i) - 3.0 * f1(i)));
				++f.count;
				ok = false;
			}
		}
		if (ok) std::printf("  ok:   linearity holds for all 12 components\n");
	}

	// --- 6. Scale invariance: scaling face by k multiplies area by k^2 ----
	// Face at z = 0 with corners at (±0.5, ±0.5, 0): area = 1, force_z = -p.
	// Same face scaled by 2: corners at (±1, ±1, 0): area = 4, force_z = -4p.
	{
		const std::array<int, 4> nodeIds{0, 1, 2, 3};
		Quad4Surface face1(nodeIds, quadratureQuad1Pt());
		Quad4Surface face2(nodeIds, quadratureQuad1Pt());

		VectorXd X1, U1, X2, U2;
		buildFaceCoords(
			{-0.5, -0.5, 0}, {+0.5, -0.5, 0}, {+0.5, +0.5, 0}, {-0.5, +0.5, 0},
			X1, U1);
		buildFaceCoords(
			{-1, -1, 0}, {+1, -1, 0}, {+1, +1, 0}, {-1, +1, 0},
			X2, U2);

		VectorXd f1, f2;
		face1.computePressureForce(X1, U1, 1.0, f1);
		face2.computePressureForce(X2, U2, 1.0, f2);

		std::printf("\nscale invariance: 2x scale -> 4x force:\n");
		Sum3D s1 = sumNodalForce(f1);
		Sum3D s2 = sumNodalForce(f2);
		f.check("small face: total_z = -1",               s1.z, -1.0);
		f.check("scaled face: total_z = -4",              s2.z, -4.0);
		f.check("ratio = 4 (area scales as k^2)",         s2.z / s1.z, 4.0);
	}

	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
