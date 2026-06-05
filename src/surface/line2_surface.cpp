#include "surface/line2_surface.h"

#include "element/shape_functions.h"

Line2Surface::Line2Surface(
	const std::array<int, 2>& nodeIds,
	const Quadrature& quadrature)
	: SurfaceElementBase<2, 1, 2>(
		std::vector<int>(nodeIds.begin(), nodeIds.end()),
		quadrature)
{
	initializeShapeCache();
}

void Line2Surface::evaluateShape(
	const Vector3d& xi,
	NMat& N,
	DnMat& dNdxi) const
{
	// Linear shape on xi in [-1, 1]. dNdxi is (2 x 1); shapes::line2 returns
	// it as a 2-vector that we copy column-by-column (which is the only
	// column here).
	Eigen::Matrix<double, 2, 1> Nv;
	Eigen::Matrix<double, 2, 1> dNv;
	shapes::line2(xi(0), Nv, dNv);
	N(0)        = Nv(0);
	N(1)        = Nv(1);
	dNdxi(0, 0) = dNv(0);
	dNdxi(1, 0) = dNv(1);
}

void Line2Surface::computePressureForce(
	const VectorXd& X0,
	const VectorXd& u,
	double pressure,
	VectorXd& fLocal) const
{
	fLocal = VectorXd::Zero(4);     // 2 nodes * 2 components

	// Current edge coordinates xcur(I, j) = X0 + u for the two end nodes.
	// SpaceDim = 2: each row is (x_1, x_2) in the deformed configuration.
	const XMat xcur = extractCurrentCoords(X0, u);

	for (const auto& gp : gaussPoints_) {
		// Tangent on the deformed edge:
		//   t(xi) = phi,xi = sum_A dN_A/dxi * x_A         (Wriggers 4.142)
		// Length |t| equals the line jacobian ds/dxi, so the integration
		// weight already includes it through the |n_outward| factor below.
		Eigen::Vector2d t = Eigen::Vector2d::Zero();
		for (int A = 0; A < 2; ++A) {
			t(0) += gp.dNdxi(A, 0) * xcur(A, 0);
			t(1) += gp.dNdxi(A, 0) * xcur(A, 1);
		}

		// Outward normal: tangent rotated 90 deg CLOCKWISE
		//   n_outward = ( t_y, -t_x )
		// With the EDGE_NODES convention (CCW around the parent element
		// interior) this points AWAY from the element. |n_outward| = |t|
		// = ds/dxi already; no separate jacobian factor is needed.
		Eigen::Vector2d nOut(t(1), -t(0));

		// Pressure force scattered to local nodes (Wriggers 4.144 with our
		// sign convention "p > 0 pushes INTO body"):
		//   f^A_i = - p * N_A * n_outward_i * w
		const double common = -pressure * gp.weight;
		for (int A = 0; A < 2; ++A) {
			fLocal(2 * A + 0) += common * gp.N(A) * nOut(0);
			fLocal(2 * A + 1) += common * gp.N(A) * nOut(1);
		}
	}
}
