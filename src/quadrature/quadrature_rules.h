#pragma once

#include "quadrature/quadrature.h"

// Concrete Gauss-Legendre quadrature rules on the parent elements used in
// this project. Each factory returns a Quadrature by value; the tables of
// points and weights are centralized here so elements do not hard-code them.
//
// Two flavors are provided:
//   * 1-point rules — "reduced integration". Cheap but rank-deficient for
//     Quad4/Hex8: hourglass modes appear and must be stabilized.
//   * 2x2 / 2x2x2 rules — "full integration". Rank-sufficient for Quad4/Hex8,
//     no hourglass modes, but more expensive per element and can lock in
//     nearly-incompressible plane-strain problems.

// 1-point quadrature on the biunit square [-1,1]^2.
// One point at (0, 0) with weight 4 (total parent area).
// Exact for polynomials up to degree 1 per argument.
// Wriggers Table 4.2, p.117.
Quadrature quadratureQuad1Pt();

// 1-point quadrature on the biunit cube [-1,1]^3.
// One point at (0, 0, 0) with weight 8 (total parent volume).
// Exact for polynomials up to degree 1 per argument.
// Wriggers Table 4.4, p.122.
Quadrature quadratureHex1Pt();

// 2x2 Gauss-Legendre quadrature on [-1,1]^2 (tensor product of the 1D
// 2-point rule). Four points at (±1/sqrt(3), ±1/sqrt(3)), weight 1 each.
// Sum of weights = 4. Exact for polynomials up to degree 3 per argument —
// full integration for Quad4. Wriggers Table 4.2, p.117.
Quadrature quadratureQuad2x2();

// 2x2x2 Gauss-Legendre quadrature on [-1,1]^3 (tensor product of the 1D
// 2-point rule). Eight points at (±1/sqrt(3), ±1/sqrt(3), ±1/sqrt(3)),
// weight 1 each. Sum of weights = 8. Exact for polynomials up to degree 3
// per argument — full integration for Hex8. Wriggers Table 4.4, p.122.
Quadrature quadratureHex2x2x2();

// 1-point quadrature on the biunit segment [-1, 1].
// One point at xi = 0 with weight 2 (length of parent segment).
// Exact for polynomials up to degree 1.
//
// Used by Line2Surface for pressure BCs on Quad4 edges (and the 1D edge
// of axisymmetric surfaces). The Quadrature struct stores the parent
// coordinate as a Vector3d for type uniformity; for a 1D rule only the
// first component is meaningful — the remaining two are zero by convention.
Quadrature quadratureLine1Pt();

// 2-point Gauss-Legendre quadrature on [-1, 1].
// Points at xi = ±1/sqrt(3) with weight 1 each. Sum of weights = 2.
// Exact for polynomials up to degree 3.
Quadrature quadratureLine2Pt();

// Centroid rules on the unit triangle and tetrahedron (Wriggers Tables 4.3, 4.5).
Quadrature quadratureTri1Pt();
Quadrature quadratureTet1Pt();
