// Static unit test for the volume-element face / edge tables — Iter 3,
// pressure-BC step 4.
//
// What this validates:
//
//   1. Element::makeSurfaceElement on a unit Quad4 (corners at (+/-1, +/-1))
//      must produce a Line2Surface whose pressure force points OUTWARD for
//      every one of the four edges. Concretely: with p = 1 and the element
//      centered at the origin, the resulting nodal force from each edge
//      must have negative dot product with the outward direction (since
//      p > 0 pushes INTO the body, the nodal force points along
//      -n_outward, which is +interior).
//
//   2. Same on a unit Hex8 (corners at (+/-1, +/-1, +/-1)) for all six
//      faces.
//
//   3. The runtime sanity check inside Quad4 / Hex8 initializeReferenceCache
//      flags a deliberately misordered Quad4 (node order reversed -> negative
//      Jacobian -> inward face normals). We can't poke FACE_NODES directly,
//      but feeding a flipped node list reproduces the same effect: every
//      edge's outward computation will point inward instead.
//
// These checks fire mostly on EDGE_NODES / FACE_NODES integrity. They run on
// a perfect reference geometry, so any failure points at the table itself
// rather than at the gmsh input. A second runtime check inside
// initializeReferenceCache catches distorted real meshes — see (3) above
// for a synthetic version of that.

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include <Eigen/Dense>

#include "core/types.h"
#include "element/hex8.h"
#include "element/quad4.h"
#include "quadrature/quadrature_rules.h"
#include "surface/line2_surface.h"
#include "surface/quad4_surface.h"

namespace {

struct Failures {
	int count = 0;
};

void fail(Failures& f, const char* msg) {
	std::printf("  FAIL: %s\n", msg);
	++f.count;
}

void ok(const char* msg) {
	std::printf("  ok:   %s\n", msg);
}

// Build a Quad4 in the reference square [-1,1]^2 with VTK-style corner
// ordering and run its initializeReferenceCache.
Quad4 buildUnitQuad4() {
	Quad4 q({0, 1, 2, 3}, quadratureQuad1Pt(), ProblemType::PlaneStrain, 0.0);
	VectorXd X0(8);
	X0 << -1, -1,  +1, -1,  +1, +1,  -1, +1;
	q.initializeReferenceCache(X0);
	return q;
}

Hex8 buildUnitHex8() {
	Hex8 h({0, 1, 2, 3, 4, 5, 6, 7}, quadratureHex1Pt(), 0.0);
	VectorXd X0(24);
	X0 <<
		-1, -1, -1,   +1, -1, -1,   +1, +1, -1,   -1, +1, -1,
		-1, -1, +1,   +1, -1, +1,   +1, +1, +1,   -1, +1, +1;
	h.initializeReferenceCache(X0);
	return h;
}

// The expected outward normal direction for each face/edge of the unit
// element. Index matches Quad4::EDGE_NODES / Hex8::FACE_NODES.
const std::array<Eigen::Vector2d, 4> kQuad4EdgeOutward{{
	Eigen::Vector2d( 0, -1),   // edge 0: eta = -1
	Eigen::Vector2d(+1,  0),   // edge 1: xi  = +1
	Eigen::Vector2d( 0, +1),   // edge 2: eta = +1
	Eigen::Vector2d(-1,  0),   // edge 3: xi  = -1
}};

const std::array<Eigen::Vector3d, 6> kHex8FaceOutward{{
	Eigen::Vector3d( 0,  0, -1),   // face 0: zeta = -1
	Eigen::Vector3d( 0,  0, +1),   // face 1: zeta = +1
	Eigen::Vector3d( 0, -1,  0),   // face 2: eta  = -1
	Eigen::Vector3d(+1,  0,  0),   // face 3: xi   = +1
	Eigen::Vector3d( 0, +1,  0),   // face 4: eta  = +1
	Eigen::Vector3d(-1,  0,  0),   // face 5: xi   = -1
}};

} // namespace

int main()
{
	std::printf("=== test_face_tables ===\n");
	Failures f;

	// --- 1. Quad4: makeSurfaceElement on every edge gives outward normal --
	{
		Quad4 q = buildUnitQuad4();
		VectorXd X0(8);
		X0 << -1, -1,  +1, -1,  +1, +1,  -1, +1;
		VectorXd u = VectorXd::Zero(8);

		std::printf("\nQuad4 unit square: outward normal per edge:\n");
		for (int e = 0; e < 4; ++e) {
			auto surf = q.makeSurfaceElement(e, quadratureLine1Pt());

			// Build a local view of X0 / u for the surface (it indexes by
			// global node ids, which here are 0..3 anyway).
			VectorXd fLocal;
			surf->computePressureForce(X0, u, 1.0, fLocal);

			// Total force on this edge = -p * L * n_outward. Sum over its
			// two nodes and check direction matches -kQuad4EdgeOutward[e].
			Eigen::Vector2d total(
				fLocal(0) + fLocal(2),
				fLocal(1) + fLocal(3));
			Eigen::Vector2d expected = -1.0 * 2.0 * kQuad4EdgeOutward[e]; // L=2

			double err = (total - expected).norm();
			if (err > 1e-12) {
				char msg[160];
				std::snprintf(msg, sizeof(msg),
					"edge %d: total = (% .3f, % .3f), expected (% .3f, % .3f)",
					e, total(0), total(1), expected(0), expected(1));
				fail(f, msg);
			} else {
				char msg[160];
				std::snprintf(msg, sizeof(msg),
					"edge %d: total = (% .3f, % .3f) matches outward n",
					e, total(0), total(1));
				ok(msg);
			}
		}
	}

	// --- 2. Hex8: makeSurfaceElement on every face gives outward normal --
	{
		Hex8 h = buildUnitHex8();
		VectorXd X0(24);
		X0 <<
			-1, -1, -1,   +1, -1, -1,   +1, +1, -1,   -1, +1, -1,
			-1, -1, +1,   +1, -1, +1,   +1, +1, +1,   -1, +1, +1;
		VectorXd u = VectorXd::Zero(24);

		std::printf("\nHex8 unit cube: outward normal per face:\n");
		for (int fc = 0; fc < 6; ++fc) {
			auto surf = h.makeSurfaceElement(fc, quadratureQuad1Pt());

			VectorXd fLocal;
			surf->computePressureForce(X0, u, 1.0, fLocal);

			// Total force = -p * A * n_outward, A = 4 for a (2x2) face.
			Eigen::Vector3d total(0, 0, 0);
			for (int A = 0; A < 4; ++A) {
				total(0) += fLocal(3 * A + 0);
				total(1) += fLocal(3 * A + 1);
				total(2) += fLocal(3 * A + 2);
			}
			Eigen::Vector3d expected = -1.0 * 4.0 * kHex8FaceOutward[fc];

			double err = (total - expected).norm();
			if (err > 1e-12) {
				char msg[200];
				std::snprintf(msg, sizeof(msg),
					"face %d: total = (% .3f, % .3f, % .3f), expected (% .3f, % .3f, % .3f)",
					fc, total(0), total(1), total(2),
					expected(0), expected(1), expected(2));
				fail(f, msg);
			} else {
				char msg[200];
				std::snprintf(msg, sizeof(msg),
					"face %d: total = (% .3f, % .3f, % .3f) matches outward n",
					fc, total(0), total(1), total(2));
				ok(msg);
			}
		}
	}

	// --- 3. makeSurfaceElement out-of-range / wrong-quadrature errors -----
	{
		Quad4 q = buildUnitQuad4();
		bool threw = false;
		try {
			(void) q.makeSurfaceElement(4, quadratureLine1Pt());
		} catch (const std::out_of_range&) {
			threw = true;
		}
		std::printf("\nQuad4 makeSurfaceElement bad index:\n");
		if (threw) ok("rejects localFaceId = 4 with std::out_of_range");
		else       fail(f, "did NOT throw on localFaceId = 4");

		threw = false;
		try {
			(void) q.makeSurfaceElement(0, quadratureQuad1Pt());
		} catch (const std::invalid_argument&) {
			threw = true;
		}
		if (threw) ok("rejects 2D quadrature on Quad4 edge");
		else       fail(f, "did NOT throw on 2D quadrature for an edge");
	}
	{
		Hex8 h = buildUnitHex8();
		bool threw = false;
		try {
			(void) h.makeSurfaceElement(6, quadratureQuad1Pt());
		} catch (const std::out_of_range&) {
			threw = true;
		}
		std::printf("\nHex8 makeSurfaceElement bad index:\n");
		if (threw) ok("rejects localFaceId = 6 with std::out_of_range");
		else       fail(f, "did NOT throw on localFaceId = 6");

		threw = false;
		try {
			(void) h.makeSurfaceElement(0, quadratureLine1Pt());
		} catch (const std::invalid_argument&) {
			threw = true;
		}
		if (threw) ok("rejects 1D quadrature on Hex8 face");
		else       fail(f, "did NOT throw on 1D quadrature for a face");
	}

	// --- 4. Reversed-orientation Quad4: initializeReferenceCache must throw -
	// Reverse the corner order so the element has negative jacobian. Every
	// edge then yields an INWARD outward computation, which the runtime
	// sanity check inside initializeReferenceCache rejects.
	{
		Quad4 q({3, 2, 1, 0}, quadratureQuad1Pt(),
			ProblemType::PlaneStrain, 0.0);
		// Same physical corners, but Quad4 reads them in id order: nodeIds_
		// is now (3, 2, 1, 0), so as it pulls Xref it sees corners in
		// reversed CCW order -> negative jacobian.
		VectorXd X0(8);
		X0 << -1, -1,  +1, -1,  +1, +1,  -1, +1;

		bool threw = false;
		try {
			q.initializeReferenceCache(X0);
		} catch (const std::runtime_error&) {
			threw = true;
		}
		std::printf("\nReversed-orientation Quad4:\n");
		if (threw) ok("initializeReferenceCache throws on inward-normal edge");
		else       fail(f, "initializeReferenceCache did NOT detect reversed orientation");
	}

	// --- 5. Reversed-orientation Hex8: same idea ---------------------------
	{
		Hex8 h({4, 5, 6, 7, 0, 1, 2, 3}, quadratureHex1Pt(), 0.0);
		// Swapping the bottom and top layers flips the zeta direction, which
		// inverts the sign of the volume Jacobian and inverts every face
		// outward normal computed via FACE_NODES.
		VectorXd X0(24);
		X0 <<
			-1, -1, -1,   +1, -1, -1,   +1, +1, -1,   -1, +1, -1,
			-1, -1, +1,   +1, -1, +1,   +1, +1, +1,   -1, +1, +1;

		bool threw = false;
		try {
			h.initializeReferenceCache(X0);
		} catch (const std::runtime_error&) {
			threw = true;
		}
		std::printf("\nReversed-orientation Hex8:\n");
		if (threw) ok("initializeReferenceCache throws on inward-normal face");
		else       fail(f, "initializeReferenceCache did NOT detect reversed orientation");
	}

	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
