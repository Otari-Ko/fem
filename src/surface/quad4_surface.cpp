#include "surface/quad4_surface.h"

#include "element/shape_functions.h"

Quad4Surface::Quad4Surface(
	const std::array<int, 4>& nodeIds,
	const Quadrature& quadrature)
	: SurfaceElementBase<4, 2, 3>(
		std::vector<int>(nodeIds.begin(), nodeIds.end()),
		quadrature)
{
	initializeShapeCache();
}

void Quad4Surface::evaluateShape(
	const Vector3d& xi,
	NMat& N,
	DnMat& dNdxi) const
{
	// Same bilinear shape as the planar Quad4 (Wriggers 4.28). The free
	// function in shapes:: writes directly into the (4 x 1) and (4 x 2)
	// matrices we already pass in.
	shapes::quad4Bilinear(xi(0), xi(1), N, dNdxi);
}

void Quad4Surface::computePressureForce(
	const VectorXd& X0,
	const VectorXd& u,
	double pressure,
	VectorXd& fLocal) const
{
	fLocal = VectorXd::Zero(12);    // 4 nodes * 3 components

	// Current face coordinates xcur(I, j) = X0 + u for the 4 corners.
	// SpaceDim = 3: each row is (x_1, x_2, x_3).
	const XMat xcur = extractCurrentCoords(X0, u);

	for (const auto& gp : gaussPoints_) {
		// Two parametric tangent vectors on the deformed face:
		//   phi,xi  = sum_A dN_A/dxi  * x_A      (3-vector)
		//   phi,eta = sum_A dN_A/deta * x_A      (3-vector)
		Eigen::Vector3d phi_xi  = Eigen::Vector3d::Zero();
		Eigen::Vector3d phi_eta = Eigen::Vector3d::Zero();
		for (int A = 0; A < 4; ++A) {
			for (int j = 0; j < 3; ++j) {
				phi_xi(j)  += gp.dNdxi(A, 0) * xcur(A, j);
				phi_eta(j) += gp.dNdxi(A, 1) * xcur(A, j);
			}
		}

		// Outward normal — Wriggers (4.136), p.144:
		//   n_outward = phi,xi  x  phi,eta
		// Magnitude |n_outward| equals the surface jacobian dA/(dxi deta),
		// so integrating with N_A * n_outward * w_g already includes the
		// face area element automatically.
		const Eigen::Vector3d nOut = phi_xi.cross(phi_eta);

		// Pressure force scattered to local nodes (Wriggers 4.144 with our
		// sign convention "p > 0 pushes INTO body"):
		//   f^A_i = - p * N_A * n_outward_i * w
		const double common = -pressure * gp.weight;
		for (int A = 0; A < 4; ++A) {
			for (int j = 0; j < 3; ++j) {
				fLocal(3 * A + j) += common * gp.N(A) * nOut(j);
			}
		}
	}
}
