#pragma once

#include "core/types.h"

// Material-axis orientation field.
//
// An anisotropic material defines its stiffness in its own local frame
// (e.g. fiber direction, lamination plane). That frame is implicitly the
// global frame in the isotropic case, but for curvilinear anisotropy
// (cylindrical / spherical reinforcement) it varies from point to point —
// the circumferential direction of a pressure vessel is different at every
// material point. We therefore attach an orientation field to a region and
// evaluate it once per Gauss point at reference-cache build time
// (Wriggers §3.3.3, structural tensors).
//
// The field maps a reference-configuration position X to an orthonormal
// triad Q = [e1 | e2 | e3] (columns) expressed in global coordinates, where
// e1/e2/e3 are the local material axes 1/2/3. The element then evaluates
// the constitutive law in the local frame:
//
//     F_loc        = Q^T F Q
//     Pk2nd_loc    = material.computeStressPk2nd(F_loc, ...)
//     Pk2nd_global = Q Pk2nd_loc Q^T
//
// Q is a geometric property of the point, NOT of the material instance, so
// one material can be shared by an entire region while every Gauss point
// carries its own Q. See src/quadrature/gauss_point.h (per-GP storage) and
// ElementBase::setOrientation (per-GP evaluation).
class MaterialOrientation {
public:
	virtual ~MaterialOrientation() = default;

	// Orthonormal local-axis triad Q = [e1 | e2 | e3] (columns) in global
	// coordinates at the reference position Xref (always 3 components; the
	// third is zero for 2D meshes). Q is proper orthogonal (det Q = +1).
	virtual Matrix3d frameAt(const Vector3d& Xref) const = 0;
};

// One proper-orthogonal crystal frame Q, independent of reference position.
// Reject non-finite/non-orthogonal matrices; never modifies material history.
class ConstantOrientation : public MaterialOrientation {
public:
	explicit ConstantOrientation(const Matrix3d& Q);
	Matrix3d frameAt(const Vector3d&) const override { return Q_; }
private:
	Matrix3d Q_;
};

// Cylindrical orientation field.
//
// At a reference point X relative to a cylinder of axis `axis` through
// `origin`:
//   e1 = radial direction (X projected perpendicular to the axis, normed)
//   e2 = axis                            — local axis 2 (axial)
//   e3 = e1 x e2                          — local axis 3 (circumferential)
//
// Column order Q = [e1 | e2 | e3] = [radial | axial | circumferential], so
// material stiffness 1/2/3 (local x/y/z) maps to radial/axial/circumferential.
// This matches the model_current convention where the stiffest axis is the
// local y (axial), the medium axis is the local z (circumferential), and the
// softest axis is the local x (radial). The triad is right-handed
// (e1 x e2 = e3, det Q = +1).
//
// Throws std::invalid_argument at construction if `axis` is (near) zero.
// frameAt aborts (assert) if X lies on the axis, where the radial direction
// is undefined.
class CylindricalOrientation : public MaterialOrientation {
public:
	// axis   — cylinder axis direction; normalized internally, need not be
	//          unit length.
	// origin — any point on the cylinder axis.
	CylindricalOrientation(const Vector3d& axis, const Vector3d& origin);

	Matrix3d frameAt(const Vector3d& Xref) const override;

private:
	Vector3d axis_;    // unit axial direction (local axis 2)
	Vector3d origin_;  // a point on the axis
};
