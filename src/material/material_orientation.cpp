#include "material/material_orientation.h"

#include <cassert>
#include <stdexcept>

ConstantOrientation::ConstantOrientation(const Matrix3d& Q) : Q_(Q)
{
	if (!Q.allFinite() || (Q.transpose() * Q - Matrix3d::Identity()).norm() > 1e-10
		|| std::abs(Q.determinant() - 1.0) > 1e-10) {
		throw std::invalid_argument("ConstantOrientation: Q must be proper orthogonal");
	}
}

CylindricalOrientation::CylindricalOrientation(
	const Vector3d& axis, const Vector3d& origin)
	: origin_(origin)
{
	const double n = axis.norm();
	if (!(n > 0.0)) {
		throw std::invalid_argument(
			"CylindricalOrientation: axis vector must be non-zero");
	}
	axis_ = axis / n;
}

Matrix3d CylindricalOrientation::frameAt(const Vector3d& Xref) const
{
	// Radial direction: position relative to the axis, with the axial
	// component removed (Gram-Schmidt against the axis).
	const Vector3d rel  = Xref - origin_;
	const Vector3d perp = rel - (rel.dot(axis_)) * axis_;

	const double rnorm = perp.norm();
	assert(rnorm > 0.0
		&& "CylindricalOrientation::frameAt: reference point lies on the "
		   "cylinder axis — radial direction is undefined");

	const Vector3d e1 = perp / rnorm;     // radial          (local axis 1, x)
	const Vector3d e2 = axis_;            // axial           (local axis 2, y)
	const Vector3d e3 = e1.cross(e2);     // circumferential (local axis 3, z)

	// Columns [e1 | e2 | e3] = [radial | axial | circumferential];
	// right-handed (e1 x e2 = e3, det = +1).
	Matrix3d Q;
	Q.col(0) = e1;
	Q.col(1) = e2;
	Q.col(2) = e3;
	return Q;
}
