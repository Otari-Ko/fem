#pragma once

#include <Eigen/Dense>

// Free-function shape evaluators on the canonical parent elements.
//
// Each function fills caller-supplied fixed-size Eigen matrices with shape
// values N_I and parent-coordinate derivatives dN_I/dxi_j at a single
// parametric point. The function makes no allocations and has no state, so
// it is safe to share between volume elements (Quad4, Hex8, ...) and
// surface elements (Line2Surface, Quad4Surface, ...) — both consume the
// same parent-domain math.
//
// Why a separate header rather than methods on the element classes:
//
//   * The math is identical in both contexts. A Hex8 face is a quadrilateral
//     in (xi, eta) with the same N_I = (1/4)(1 +- xi)(1 +- eta) as the
//     planar Quad4. Embedding it in the Quad4 class would couple a 3D
//     surface element to the 2D volume element; embedding it in Hex8 makes
//     it accessible only from there. A free namespace removes both
//     dependencies.
//
//   * Node-numbering conventions are encoded once here. Element classes
//     just call into these functions; if a future element family wants a
//     different node order it ships its own evaluator.
//
// Conventions
//   * Quad4 nodes (xi_I, eta_I), counter-clockwise viewed from +z:
//       I=0: (-1,-1)   I=1: (+1,-1)   I=2: (+1,+1)   I=3: (-1,+1)
//   * Hex8 nodes (xi_I, eta_I, zeta_I) — VTK cell type 12 / Wriggers (4.40):
//       I=0: (-1,-1,-1)   I=4: (-1,-1,+1)
//       I=1: (+1,-1,-1)   I=5: (+1,-1,+1)
//       I=2: (+1,+1,-1)   I=6: (+1,+1,+1)
//       I=3: (-1,+1,-1)   I=7: (-1,+1,+1)
//   * Line2 nodes on xi in [-1, 1]:  I=0: -1   I=1: +1.
namespace shapes {

// Quad4 bilinear shape functions — Wriggers (4.28), p.114:
//   N_I = (1/4)(1 + xi_I xi)(1 + eta_I eta).
inline void quad4Bilinear(
	double xi, double eta,
	Eigen::Matrix<double, 4, 1>& N,
	Eigen::Matrix<double, 4, 2>& dNdxi)
{
	constexpr double kXi[4]  = {-1.0, +1.0, +1.0, -1.0};
	constexpr double kEta[4] = {-1.0, -1.0, +1.0, +1.0};
	for (int I = 0; I < 4; ++I) {
		N(I)        = 0.25 * (1.0 + kXi[I] * xi) * (1.0 + kEta[I] * eta);
		dNdxi(I, 0) = 0.25 * kXi[I]  * (1.0 + kEta[I] * eta);
		dNdxi(I, 1) = 0.25 * kEta[I] * (1.0 + kXi[I]  * xi);
	}
}

// Hex8 trilinear shape functions — Wriggers (4.40), p.119:
//   N_I = (1/8)(1 + xi_I xi)(1 + eta_I eta)(1 + zeta_I zeta).
inline void hex8Trilinear(
	double xi, double eta, double zeta,
	Eigen::Matrix<double, 8, 1>& N,
	Eigen::Matrix<double, 8, 3>& dNdxi)
{
	constexpr double kXi[8]   = {-1.0, +1.0, +1.0, -1.0, -1.0, +1.0, +1.0, -1.0};
	constexpr double kEta[8]  = {-1.0, -1.0, +1.0, +1.0, -1.0, -1.0, +1.0, +1.0};
	constexpr double kZeta[8] = {-1.0, -1.0, -1.0, -1.0, +1.0, +1.0, +1.0, +1.0};
	for (int I = 0; I < 8; ++I) {
		double a = 1.0 + kXi[I]   * xi;
		double b = 1.0 + kEta[I]  * eta;
		double c = 1.0 + kZeta[I] * zeta;
		N(I)        = 0.125 * a * b * c;
		dNdxi(I, 0) = 0.125 * kXi[I]   * b * c;
		dNdxi(I, 1) = 0.125 * kEta[I]  * a * c;
		dNdxi(I, 2) = 0.125 * kZeta[I] * a * b;
	}
}

// Line2 linear shape functions on xi in [-1, 1]:
//   N_0(xi) = (1 - xi) / 2,    N_1(xi) = (1 + xi) / 2.
// Used by Line2Surface (rebra of 2D pressure BCs and the 1D edge of an
// axisymmetric surface).
inline void line2(
	double xi,
	Eigen::Matrix<double, 2, 1>& N,
	Eigen::Matrix<double, 2, 1>& dNdxi)
{
	N(0)     =  0.5 * (1.0 - xi);
	N(1)     =  0.5 * (1.0 + xi);
	dNdxi(0) = -0.5;
	dNdxi(1) = +0.5;
}

} // namespace shapes
