#pragma once

#include <array>

#include "quadrature/quadrature.h"
#include "surface/surface_element_base.h"

// Two-node axisymmetric "edge" surface element — the axisymmetric analogue
// of Line2Surface. Same parametric topology as Line2Surface (segment xi in
// [-1, 1], 2 nodes embedded in the 2D meridional plane), but the integrand
// carries an extra factor of 2*pi * x_1, where x_1 is the deformed radial
// coordinate (X_1 + u_1) at the integration point.
//
// Why a separate class instead of a flag inside Line2Surface (Iter 3 plan):
//   * The pressure force on a 2D edge has no implicit radial weighting; an
//     "axisymmetric" flag inside Line2Surface would force every other 2D
//     pressure load to carry an unused conditional in the inner loop.
//   * The axisymmetric volume element (Quad4 in ProblemType::Axisymmetric
//     mode) ALREADY multiplies its volume integral by 2*pi*X_1 (Wriggers
//     4.117). The pressure force must apply the same factor — but on the
//     CURRENT radius x_1, since the load is follower (Wriggers 4.142
//     plus the axisymmetric area element). Keeping these two paths
//     symmetric — one element class for each problem type — matches the
//     volume-element design (Quad4 has its problemType built in, not a
//     run-time toggle on every operation).
//
// Outward-normal convention: identical to Line2Surface — node 0 -> node 1
// traverses the edge with the parent volume's interior on the LEFT, and
// the outward normal computed by computePressureForce is
//
//     n_out = (t_y, -t_x),    t = phi,xi.
//
// Total nodal force from the integration:
//
//     f^A_i = - p * N_A * n_out_i * (2*pi * x_1) * w
//
// where x_1 at the GP is the bilinear interpolation of the two end-node
// current radii, x_1(xi) = sum_A N_A(xi) * (X_A_1 + u_A_1).
//
// Sign convention: positive p pushes INTO the body (along -n_out).
class Line2SurfaceAxisym : public SurfaceElementBase<2, 1, 2> {
public:
	Line2SurfaceAxisym(
		const std::array<int, 2>& nodeIds,
		const Quadrature& quadrature);

	void computePressureForce(
		const VectorXd& X0,
		const VectorXd& u,
		double pressure,
		VectorXd& fLocal) const override;

protected:
	void evaluateShape(
		const Vector3d& xi,
		NMat& N,
		DnMat& dNdxi) const override;
};
