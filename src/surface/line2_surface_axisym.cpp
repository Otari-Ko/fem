#include "surface/line2_surface_axisym.h"

#include <cassert>
#include <numbers>

#include "element/shape_functions.h"

Line2SurfaceAxisym::Line2SurfaceAxisym(
	const std::array<int, 2>& nodeIds,
	const Quadrature& quadrature)
	: SurfaceElementBase<2, 1, 2>(
		std::vector<int>(nodeIds.begin(), nodeIds.end()),
		quadrature)
{
	initializeShapeCache();
}

void Line2SurfaceAxisym::evaluateShape(
	const Vector3d& xi,
	NMat& N,
	DnMat& dNdxi) const
{
	Eigen::Matrix<double, 2, 1> Nv;
	Eigen::Matrix<double, 2, 1> dNv;
	shapes::line2(xi(0), Nv, dNv);
	N(0)        = Nv(0);
	N(1)        = Nv(1);
	dNdxi(0, 0) = dNv(0);
	dNdxi(1, 0) = dNv(1);
}

void Line2SurfaceAxisym::computePressureForce(
	const VectorXd& X0,
	const VectorXd& u,
	double pressure,
	VectorXd& fLocal) const
{
	fLocal = VectorXd::Zero(4);

	const XMat xcur = extractCurrentCoords(X0, u);

	for (const auto& gp : gaussPoints_) {
		// Tangent on the deformed edge (Wriggers 4.142). Length |t| = ds/dxi.
		Eigen::Vector2d t = Eigen::Vector2d::Zero();
		for (int A = 0; A < 2; ++A) {
			t(0) += gp.dNdxi(A, 0) * xcur(A, 0);
			t(1) += gp.dNdxi(A, 0) * xcur(A, 1);
		}

		// Outward normal — same convention as Line2Surface.
		const Eigen::Vector2d nOut(t(1), -t(0));

		// Current radius x_1 at this GP. Both end-node current radii are
		// in xcur(A, 0); shape values cached in gp.N.
		double rGp = 0.0;
		for (int A = 0; A < 2; ++A) {
			rGp += gp.N(A) * xcur(A, 0);
		}
		assert(rGp > 0.0
			&& "Line2SurfaceAxisym: current radius at GP must be > 0 "
			"(symmetry axis should be excluded from the loaded boundary)");

		// Sign convention: positive p pushes INTO the body.
		// Axisymmetric area element: dA = 2*pi * x_1 * ds, so the integrand
		// already includes a factor of 2*pi * x_1 relative to the planar
		// Line2Surface path.
		const double common = -pressure * gp.weight * 2.0 * std::numbers::pi * rGp;
		for (int A = 0; A < 2; ++A) {
			fLocal(2 * A + 0) += common * gp.N(A) * nOut(0);
			fLocal(2 * A + 1) += common * gp.N(A) * nOut(1);
		}
	}
}
