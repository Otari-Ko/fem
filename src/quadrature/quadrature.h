#pragma once

#include <vector>

#include "core/types.h"

// Quadrature rule on a parent (reference) element domain.
//
// A rule is a finite set of sample points (xi, w) such that for any smooth
// function g on the parent domain:
//     integral(g) over parent  approximately  sum_i w_i * g(xi_i).
// See Wriggers Ch. 4.1, (4.24)-(4.25), (4.37)-(4.38), (4.46)-(4.47),
// Tables 4.1-4.5.
//
// Design notes (see docs/quadrature_design.md):
//   * This is a plain data aggregate. There is no inheritance, no polymorphism,
//     and no shared ownership: concrete rules are produced by free factory
//     functions in quadrature_rules.h that return Quadrature by value.
//   * The `dim` tag lets elements assert that the supplied rule matches their
//     parent domain dimension.
//   * Parent coordinates are always stored as a 3-vector for type uniformity;
//     for a 2D rule the third component is zero by convention.
//   * The rule is consumed at Element construction time: the element unpacks
//     the points into its own GaussPoints and does not retain the Quadrature
//     itself. The same rule can therefore be safely shared between many
//     elements that live on the same parent domain.
struct Quadrature {
	// One integration point: parent-space location and integration weight.
	struct Point {
		Vector3d xi;     // for a 2D rule xi(2) == 0
		double   weight; // sum over all points equals the parent-domain measure
	};

	std::vector<Point> points;

	// Parent-domain dimension: 2 for rules on [-1,1]^2, 3 for rules on [-1,1]^3.
	int dim;
};

// Scalar integration of a function over the parent domain using the given rule.
//
//   rule  — quadrature rule (points + weights).
//   f     — callable with signature double(const Vector3d& xi) returning the
//           integrand value at the parent-space sample point.
//
// Returns sum_i w_i * f(xi_i). Useful for unit testing quadrature rules
// (integrate test polynomials, compare with exact values) and for checking
// shape-function properties (partition of unity, orthogonality, etc.).
//
// For element-level integration with detJ and geometry the elements implement
// their own loops — this helper is purely on the parent domain.
template<typename F>
double integrateOnRule(const Quadrature& rule, F&& f)
{
	double sum = 0.0;
	for (const auto& p : rule.points) {
		sum += p.weight * f(p.xi);
	}
	return sum;
}
