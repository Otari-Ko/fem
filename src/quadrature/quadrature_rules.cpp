#include "quadrature/quadrature_rules.h"

#include <array>
#include <cmath>

namespace {

// One sample of a 1D Gauss-Legendre rule on [-1, 1].
struct GL1DPoint {
	double xi;
	double w;
};

// 1D Gauss-Legendre 2-point rule: xi = ±1/sqrt(3), weight = 1.
// Sum of weights = 2 (length of parent interval). Exactly integrates
// polynomials up to degree 3.
//
// The 2D and 3D factories below are tensor products of this rule:
//   area weight = w_xi * w_eta
//   volume weight = w_xi * w_eta * w_zeta
// This construction automatically gives the correct sum of weights
// (area = 4, volume = 8) without any magic constants in the 2D/3D code.
std::array<GL1DPoint, 2> gaussLegendre1D_2pt()
{
	const double a = 1.0 / std::sqrt(3.0);
	return {GL1DPoint{-a, 1.0}, GL1DPoint{+a, 1.0}};
}

} // namespace

Quadrature quadratureQuad1Pt()
{
	Quadrature q;
	q.dim = 2;
	q.points.push_back({Vector3d(0.0, 0.0, 0.0), 4.0});
	return q;
}

Quadrature quadratureHex1Pt()
{
	Quadrature q;
	q.dim = 3;
	q.points.push_back({Vector3d(0.0, 0.0, 0.0), 8.0});
	return q;
}

Quadrature quadratureQuad2x2()
{
	Quadrature q;
	q.dim = 2;
	q.points.reserve(4);
	const auto pts1d = gaussLegendre1D_2pt();
	for (const auto& py : pts1d) {
		for (const auto& px : pts1d) {
			q.points.push_back({
				Vector3d(px.xi, py.xi, 0.0),
				px.w * py.w
			});
		}
	}
	return q;
}

Quadrature quadratureHex2x2x2()
{
	Quadrature q;
	q.dim = 3;
	q.points.reserve(8);
	const auto pts1d = gaussLegendre1D_2pt();
	for (const auto& pz : pts1d) {
		for (const auto& py : pts1d) {
			for (const auto& px : pts1d) {
				q.points.push_back({
					Vector3d(px.xi, py.xi, pz.xi),
					px.w * py.w * pz.w
				});
			}
		}
	}
	return q;
}

Quadrature quadratureLine1Pt()
{
	Quadrature q;
	q.dim = 1;
	q.points.push_back({Vector3d(0.0, 0.0, 0.0), 2.0});
	return q;
}

Quadrature quadratureLine2Pt()
{
	Quadrature q;
	q.dim = 1;
	q.points.reserve(2);
	const auto pts1d = gaussLegendre1D_2pt();
	for (const auto& p : pts1d) {
		q.points.push_back({Vector3d(p.xi, 0.0, 0.0), p.w});
	}
	return q;
}

Quadrature quadratureTri1Pt() {
	return {{{Vector3d(1.0 / 3.0, 1.0 / 3.0, 0.0), 0.5}}, 2};
}

Quadrature quadratureTet1Pt() {
	return {{{Vector3d::Constant(0.25), 1.0 / 6.0}}, 3};
}
