#include "surface/tri3_surface.h"

Tri3Surface::Tri3Surface(
	const std::array<int, 3>& nodeIds, const Quadrature& quadrature)
	: SurfaceElementBase<3, 2, 3>(
		std::vector<int>(nodeIds.begin(), nodeIds.end()), quadrature) {
	initializeShapeCache();
}

void Tri3Surface::evaluateShape(const Vector3d& xi, NMat& N, DnMat& dNdxi) const {
	N << 1.0 - xi(0) - xi(1), xi(0), xi(1);
	dNdxi << -1.0, -1.0,
	           1.0,  0.0,
	           0.0,  1.0;
}

void Tri3Surface::computePressureForce(
	const VectorXd& X0, const VectorXd& u, double pressure,
	VectorXd& fLocal) const {
	const XMat xcur = extractCurrentCoords(X0, u);
	const Vector3d tangentXi = (xcur.row(1) - xcur.row(0)).transpose();
	const Vector3d tangentEta = (xcur.row(2) - xcur.row(0)).transpose();
	// The cross product includes the surface Jacobian (Wriggers 4.136).
	const Vector3d traction = -pressure * tangentXi.cross(tangentEta);
	fLocal.setZero(9);
	for (const auto& gp : gaussPoints_) {
		for (int a = 0; a < 3; ++a) {
			fLocal.segment<3>(3 * a) += (gp.weight * gp.N(a)) * traction;
		}
	}
}
