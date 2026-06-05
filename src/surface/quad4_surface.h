#pragma once

#include <array>

#include "quadrature/quadrature.h"
#include "surface/surface_element_base.h"

// Four-node quadrilateral surface element — used for 3D pressure boundary
// conditions (a face of a Hex8 or any other 3D volume element). Embedded in
// 3D space (SpaceDim = 3); the parametric domain is the square (xi, eta)
// in [-1, 1]^2 (ParamDim = 2). The shape functions are the same bilinear
// Lagrange functions used by the planar Quad4 (Wriggers 4.28); only the
// embedding dimension differs.
//
// Outward-normal convention: the four node ids must be supplied in the
// order set by the parent volume element's FACE_NODES table — i.e. so that
// going 0 -> 1 -> 2 -> 3 traces the face counter-clockwise when viewed from
// OUTSIDE the parent element. With that order, the cross product
//
//     n_outward = phi,xi  x  phi,eta                     (Wriggers 4.136)
//
// points away from the parent element. Volume Element::makeSurfaceElement
// is responsible for supplying the node ids in this order — see hex8.cpp /
// FACE_NODES in iteration step 4 of the pressure-BC plan.
//
// |n_outward| equals the surface jacobian dA/(dxi deta) at the integration
// point, so the integration weight already includes it; there is no
// separate detJ factor.
//
// Sign convention for the pressure load (Wriggers 4.144):
//
//     f^A = - p * N_A(xi, eta) * n_outward * w           summed over GPs
//
// A POSITIVE pressure pushes INTO the body (along -n_outward).
class Quad4Surface : public SurfaceElementBase<4, 2, 3> {
public:
	// Build a Quad4Surface with the given 2D quadrature rule (1-pt or 2x2).
	// The four node ids must be passed in outward-CCW order documented above.
	Quad4Surface(
		const std::array<int, 4>& nodeIds,
		const Quadrature& quadrature);

	// Compute the pressure-induced nodal force; see SurfaceElement.h for
	// the full contract. fLocal is sized to 12 (= 4 nodes * 3 components),
	// laid out as fLocal(3*A + i).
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
