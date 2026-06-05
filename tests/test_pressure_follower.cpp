// Iter 3 step 8 — pressure-follower verification.
//
// A pressure load is "follower" when its direction is bound to the deformed
// outward normal of the surface, NOT to the reference normal (Wriggers
// 4.142, 4.144). The straightforward way to expose that property is to
// rigidly rotate the body and watch the assembled fExt rotate with it.
//
// Setup:
//   * Single Quad4 in plane strain, edge 1 (xi = +1, outward = +x in
//     the reference configuration) loaded by a uniform unit pressure.
//   * Apply a rigid 90-deg counter-clockwise rotation about the origin
//     by *prescribing* the displacement field
//         u(X) = (R - I) X,   R = [[0, -1], [1, 0]].
//     The deformed configuration is then phi(X) = R X, the loaded edge
//     points along +y, and the deformed outward normal of that edge is
//     R * x_hat = +y.
//
// What follower-correctness means in numbers:
//   * |fExt_total|  is invariant under the rotation (= p * L, with our sign
//     convention -p * L * n_def). Both reference- and follower-load
//     formulations preserve this — magnitude alone does NOT distinguish
//     them.
//   * Direction of fExt_total rotates by the SAME 90 deg as the body. A
//     reference-frame ("dead") load would still point along -x in the
//     deformed configuration; the follower load rotates with the body
//     so it points along -y. We check both magnitude AND direction.
//
// We compute fExt at three configurations:
//   t = 0           (u = 0, identity)        -> total = (-p L,  0)
//   t = 0.5         (u = 0.5 (R-I) X)        -> intermediate; magnitude
//                                                 still p * L; direction
//                                                 partway toward (0, -p L).
//   t = 1.0         (u = (R-I) X, full 90°)  -> total = ( 0,    -p L)
//
// The 0.5 case in particular is what cleanly distinguishes a follower
// from a dead load: a dead load at t = 0.5 still gives (-p L, 0); a
// follower load gives a vector with smaller |fx|, nonzero |fy|, and
// magnitude STILL equal to p L.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

#include <Eigen/Dense>

#include "assembler/serial_assembler.h"
#include "bc/boundary_spec.h"
#include "bc/compile_bcs.h"
#include "core/types.h"
#include "element/quad4.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"

namespace {

struct Failures { int count = 0; };

void check(Failures& f, const char* name, bool ok) {
	if (ok) std::printf("  ok:   %s\n", name);
	else { std::printf("  FAIL: %s\n", name); ++f.count; }
}

void checkClose(Failures& f, const char* name,
	double got, double expected, double tol)
{
	double err = std::abs(got - expected);
	if (err <= tol) {
		std::printf("  ok:   %-55s got % .6e\n", name, got);
	} else {
		std::printf("  FAIL: %-55s got % .6e, expected % .6e (err %.2e > tol %.1e)\n",
			name, got, expected, err, tol);
		++f.count;
	}
}

std::unique_ptr<Mesh> buildUnitMesh()
{
	VectorXd X0(8);
	X0 << 0, 0,
	      1, 0,
	      1, 1,
	      0, 1;

	std::vector<std::unique_ptr<Element>> elements;
	auto material = std::make_shared<NeoHookean>(3.846e5, 8.333e5);
	elements.push_back(std::make_unique<Quad4>(
		std::array<int, 4>{0, 1, 2, 3},
		quadratureQuad1Pt(),
		ProblemType::PlaneStrain, 0.0));

	auto mesh = std::make_unique<Mesh>(
		/*dim=*/2, X0, std::move(elements), material, 1000.0);
	mesh->addFacetSet("right", { Facet{0, 1} });
	return mesh;
}

// Apply u = alpha * (R - I) X to every node, where R = R(theta) and
// theta = pi/2 * alpha (so alpha = 0 -> identity, alpha = 1 -> 90 deg CCW).
//
// Note: alpha != 1 is NOT a rigid rotation — the actual deformation has
// non-zero strain. We only use the alpha = 0 and alpha = 1 cases for the
// rigid-body checks. For the alpha = 0.5 case we check direction only;
// the magnitude of fExt depends on the NON-rigid edge geometry there
// (the edge is shorter and tilted, but the deformed normal is still
// well-defined).
//
// To get a TRUE rigid rotation at alpha = 0.5 we would need
//   u = [R(pi/4) - I] X
// directly — which is what we do here:
void applyRigidRotation(Mesh& mesh, double thetaRadians)
{
	const double c = std::cos(thetaRadians);
	const double s = std::sin(thetaRadians);
	VectorXd& u = mesh.u();
	const VectorXd& X0 = mesh.X0();
	for (int n = 0; n < mesh.numNodes(); ++n) {
		const double X = X0(2 * n + 0);
		const double Y = X0(2 * n + 1);
		// x_def = R X = (c X - s Y, s X + c Y); u = x_def - X.
		u(2 * n + 0) = (c * X - s * Y) - X;
		u(2 * n + 1) = (s * X + c * Y) - Y;
	}
}

// Total nodal force, summed over all nodes.
Eigen::Vector2d totalForce(const VectorXd& fExt)
{
	Eigen::Vector2d t(0, 0);
	for (int n = 0; n < fExt.size() / 2; ++n) {
		t(0) += fExt(2 * n + 0);
		t(1) += fExt(2 * n + 1);
	}
	return t;
}

} // namespace

int main()
{
	std::printf("=== test_pressure_follower ===\n");
	Failures f;

	const double p = 1.0;
	const double L = 1.0;        // edge length in reference config
	const double expectedMag = p * L;

	auto mesh = buildUnitMesh();

	BoundarySpec spec;
	PressureBc pbc;
	pbc.groupName = "right";
	pbc.baseValue = p;
	spec.pressure.push_back(pbc);

	BoundaryConditions bcs = compileBoundarySpec(spec, *mesh);

	SerialAssembler asmb;
	VectorXd fExt;

	// --- (a) Reference configuration (theta = 0): outward = +x ----------
	mesh->u() = VectorXd::Zero(mesh->numDofs());
	asmb.assembleExternalForce(*mesh, 0.0, bcs.pressureLoads, fExt);
	std::printf("\n(a) theta = 0:\n");
	{
		const Eigen::Vector2d t = totalForce(fExt);
		std::printf("  total fExt = (% .4e, % .4e), |t| = %.4e\n",
			t(0), t(1), t.norm());
		checkClose(f, "(a) total f_x = -p L",   t(0), -expectedMag, 1e-10);
		checkClose(f, "(a) total f_y = 0",      t(1),           0.0, 1e-10);
		checkClose(f, "(a) |fExt_total| = p L", t.norm(), expectedMag, 1e-10);
	}

	// --- (b) Rigid 90-deg CCW rotation: outward rotates -x -> +y, force
	//        along -outward becomes -y. ----------------------------------
	applyRigidRotation(*mesh, std::asin(1.0) /* pi/2 */);
	asmb.assembleExternalForce(*mesh, 0.0, bcs.pressureLoads, fExt);
	std::printf("\n(b) theta = pi/2 (rigid 90 deg CCW):\n");
	{
		const Eigen::Vector2d t = totalForce(fExt);
		std::printf("  total fExt = (% .4e, % .4e), |t| = %.4e\n",
			t(0), t(1), t.norm());
		checkClose(f, "(b) total f_x = 0",       t(0),          0.0, 1e-10);
		checkClose(f, "(b) total f_y = -p L",    t(1), -expectedMag, 1e-10);
		checkClose(f, "(b) |fExt_total| = p L (preserved)",
			t.norm(), expectedMag, 1e-10);
	}

	// --- (c) Rigid 45-deg rotation: outward = (cos45, sin45);
	//        force = -p L * outward.  Magnitude still p L.  Discriminator
	//        from a "dead" reference-frame load (which would still point
	//        along (-p L, 0)). -----------------------------------------
	const double theta = std::acos(-1.0) / 4.0;   // pi/4
	applyRigidRotation(*mesh, theta);
	asmb.assembleExternalForce(*mesh, 0.0, bcs.pressureLoads, fExt);
	std::printf("\n(c) theta = pi/4 (rigid 45 deg CCW):\n");
	{
		const Eigen::Vector2d t = totalForce(fExt);
		const double s = std::sin(theta);
		const double c = std::cos(theta);
		const Eigen::Vector2d expected(-expectedMag * c, -expectedMag * s);
		std::printf("  total fExt = (% .4e, % .4e), |t| = %.4e\n",
			t(0), t(1), t.norm());
		std::printf("  expected   = (% .4e, % .4e)\n",
			expected(0), expected(1));
		checkClose(f, "(c) total f_x = -p L cos(theta)",
			t(0), expected(0), 1e-10);
		checkClose(f, "(c) total f_y = -p L sin(theta)",
			t(1), expected(1), 1e-10);
		checkClose(f, "(c) |fExt_total| = p L (preserved)",
			t.norm(), expectedMag, 1e-10);

		// Direct discriminator: a dead-load fExt would have f_y = 0. With
		// the follower coupling, f_y = -p L sin(theta) ≈ -0.707 p L.
		// Reject any implementation where |f_y| < 0.1 * p L.
		check(f, "(c) f_y has the follower signature (|f_y| > 0.1 p L)",
			std::abs(t(1)) > 0.1 * expectedMag);
	}

	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
