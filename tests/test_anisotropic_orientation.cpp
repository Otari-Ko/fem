// Material-axis orientation (local frame for anisotropy).
//
// Two checks, no anisotropic material required:
//
//   1. CylindricalOrientation builds a proper orthonormal triad
//      Q = [radial | axial | circumferential] at sample points, with
//      det Q = +1 and the expected axis directions.
//
//   2. Isotropic invariance. For an isotropic hyperelastic material the
//      stress response satisfies S(Q^T F Q) = Q^T S(F) Q for any orthogonal
//      Q (material isotropy), so the oriented evaluation
//      Q S(Q^T F Q) Q^T collapses back to S(F). The element internal force
//      must therefore be bit-for-bit (to round-off) identical with and
//      without an orientation field attached — for both Hex8 (3D) and
//      Quad4 (plane strain). This exercises the full rotation plumbing
//      (GaussPoint Q storage, ElementBase::setOrientation, the oriented
//      stress wrappers in both elements) using only NeoHookean.
//
// The "debug on isotropic, then switch material to anisotropic without
// touching the mesh/BCs" workflow relies on exactly this invariance.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/hex8.h"
#include "element/quad4.h"
#include "material/material_orientation.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"

namespace {

bool checkOrthonormalProper(const Matrix3d& Q, const char* tag)
{
	const Matrix3d shouldBeI = Q.transpose() * Q;
	const double orthoErr = (shouldBeI - Matrix3d::Identity()).cwiseAbs().maxCoeff();
	const double det = Q.determinant();
	std::printf("  [%s] orthonormality err = %.3e, det = %.6f\n",
		tag, orthoErr, det);
	return orthoErr < 1e-12 && std::abs(det - 1.0) < 1e-12;
}

bool vecClose(const Vector3d& a, const Vector3d& b)
{
	return (a - b).cwiseAbs().maxCoeff() < 1e-12;
}

// Build a single-element mesh (Hex8 unit cube), optionally attach a
// cylindrical orientation, impose a fixed linear displacement field, and
// return the assembled internal force.
VectorXd hex8InternalForce(
	std::shared_ptr<const MaterialOrientation> orientation,
	const VectorXd& u)
{
	auto material = std::make_shared<NeoHookean>(3.846e5, 8.333e5);
	VectorXd X0(24);
	X0 << 0,0,0,  1,0,0,  1,1,0,  0,1,0,
	      0,0,1,  1,0,1,  1,1,1,  0,1,1;

	Quadrature quad = quadratureHex1Pt();
	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(std::make_unique<Hex8>(
		std::array<int, 8>{0,1,2,3,4,5,6,7}, quad, /*hourglass=*/0.0));
	Mesh mesh(/*dim=*/3, X0, std::move(elements), material, /*rho=*/1000.0);

	for (auto& e : mesh.elements()) {
		e->setOrientation(orientation);   // null => no-op
	}

	mesh.u() = u;

	SerialAssembler assembler;
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, /*dt=*/0.0, fInt);
	return fInt;
}

// Same idea for a Quad4 unit square (plane strain).
VectorXd quad4InternalForce(
	std::shared_ptr<const MaterialOrientation> orientation,
	const VectorXd& u)
{
	auto material = std::make_shared<NeoHookean>(3.846e5, 8.333e5);
	VectorXd X0(8);
	X0 << 0,0,  1,0,  1,1,  0,1;

	Quadrature quad = quadratureQuad1Pt();
	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(std::make_unique<Quad4>(
		std::array<int, 4>{0,1,2,3}, quad, ProblemType::PlaneStrain,
		/*hourglass=*/0.0));
	Mesh mesh(/*dim=*/2, X0, std::move(elements), material, /*rho=*/1000.0);

	for (auto& e : mesh.elements()) {
		e->setOrientation(orientation);
	}

	mesh.u() = u;

	SerialAssembler assembler;
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, /*dt=*/0.0, fInt);
	return fInt;
}

}  // namespace

int main()
{
	std::printf("=== test_anisotropic_orientation ===\n");
	bool ok = true;

	// --- Check 1: cylindrical frame geometry --------------------------------
	// Axis Z through the global origin.
	CylindricalOrientation cyl(Vector3d::UnitZ(), Vector3d::Zero());

	// At (2, 0, 0): radial = +x, axial = +z, circumferential = -y.
	// Column order is [radial | axial | circumferential] = local x/y/z.
	{
		const Matrix3d Q = cyl.frameAt(Vector3d(2.0, 0.0, 0.0));
		ok &= checkOrthonormalProper(Q, "cyl@(2,0,0)");
		const bool e1 = vecClose(Q.col(0), Vector3d(1, 0, 0));   // radial
		const bool e2 = vecClose(Q.col(1), Vector3d(0, 0, 1));   // axial
		const bool e3 = vecClose(Q.col(2), Vector3d(0, -1, 0));  // circumferential
		std::printf("  [cyl@(2,0,0)] radial=%d axial=%d circ=%d\n", e1, e2, e3);
		ok &= e1 && e2 && e3;
	}

	// At (0, 3, 0): radial = +y, axial = +z, circumferential = +x.
	{
		const Matrix3d Q = cyl.frameAt(Vector3d(0.0, 3.0, 0.0));
		ok &= checkOrthonormalProper(Q, "cyl@(0,3,0)");
		ok &= vecClose(Q.col(0), Vector3d(0, 1, 0));   // radial
		ok &= vecClose(Q.col(1), Vector3d(0, 0, 1));   // axial
		ok &= vecClose(Q.col(2), Vector3d(1, 0, 0));   // circumferential
	}

	// --- Check 2a: isotropic invariance, Hex8 -------------------------------
	// A generic (non-symmetric) linear displacement field u_i = A_ij X_j, so
	// F = I + A includes stretch and shear. An off-axis, off-origin cylinder
	// makes Q non-trivial at the element's Gauss point.
	auto fieldHex = std::make_shared<CylindricalOrientation>(
		Vector3d(0.3, 1.0, 0.2), Vector3d(-0.5, -0.5, 0.0));
	{
		Matrix3d A;
		A << 0.05, 0.03, -0.02,
		     0.01, 0.04,  0.02,
		    -0.03, 0.00,  0.06;
		VectorXd X0(24);
		X0 << 0,0,0,  1,0,0,  1,1,0,  0,1,0,
		      0,0,1,  1,0,1,  1,1,1,  0,1,1;
		VectorXd u(24);
		for (int n = 0; n < 8; ++n) {
			const Vector3d X(X0(3*n+0), X0(3*n+1), X0(3*n+2));
			const Vector3d uu = A * X;
			u(3*n+0) = uu(0);
			u(3*n+1) = uu(1);
			u(3*n+2) = uu(2);
		}

		const VectorXd fPlain    = hex8InternalForce(nullptr,   u);
		const VectorXd fOriented = hex8InternalForce(fieldHex,  u);
		const double diff = (fPlain - fOriented).cwiseAbs().maxCoeff();
		const double scale = fPlain.cwiseAbs().maxCoeff();
		const double rel = diff / (scale > 0.0 ? scale : 1.0);
		std::printf("  [hex8 invariance] max|df| = %.3e  rel = %.3e\n", diff, rel);
		ok &= rel < 1e-10;
	}

	// --- Check 2b: isotropic invariance, Quad4 (plane strain) ---------------
	auto fieldQuad = std::make_shared<CylindricalOrientation>(
		Vector3d::UnitZ(), Vector3d(0.2, -0.3, 0.0));
	{
		Matrix2d A;
		A << 0.05, 0.03,
		     0.02, 0.04;
		VectorXd X0(8);
		X0 << 0,0,  1,0,  1,1,  0,1;
		VectorXd u(8);
		for (int n = 0; n < 4; ++n) {
			const Vector2d X(X0(2*n+0), X0(2*n+1));
			const Vector2d uu = A * X;
			u(2*n+0) = uu(0);
			u(2*n+1) = uu(1);
		}

		const VectorXd fPlain    = quad4InternalForce(nullptr,    u);
		const VectorXd fOriented = quad4InternalForce(fieldQuad,  u);
		const double diff = (fPlain - fOriented).cwiseAbs().maxCoeff();
		const double scale = fPlain.cwiseAbs().maxCoeff();
		const double rel = diff / (scale > 0.0 ? scale : 1.0);
		std::printf("  [quad4 invariance] max|df| = %.3e  rel = %.3e\n", diff, rel);
		ok &= rel < 1e-10;
	}

	if (!ok) {
		std::printf("FAIL\n");
		return EXIT_FAILURE;
	}
	std::printf("PASS\n");
	return EXIT_SUCCESS;
}
