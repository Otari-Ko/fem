#pragma once

#include <array>

#include "quadrature/quadrature.h"
#include "surface/surface_element_base.h"

// Two-node line surface element — used for 2D pressure boundary conditions
// (an edge of a Quad4 or any other planar volume element). Embedded in 2D
// space (SpaceDim = 2); the parametric domain is the segment xi in [-1, 1]
// (ParamDim = 1).
//
// Outward-normal convention: the two node ids must be supplied in the
// order set by the parent volume element's EDGE_NODES table — i.e. so that
// going from node 0 to node 1 traverses the edge with the element interior
// on the LEFT of the tangent. Then the outward normal computed by
// computePressureForce
//
//     n_outward = ( t_y, -t_x )           where t = phi,xi  (Wriggers 4.142)
//
// (i.e. the tangent rotated 90 degrees CLOCKWISE) points away from the
// parent element. Volume Element::makeSurfaceElement is responsible for
// supplying the node ids in this order — see quad4.cpp / EDGE_NODES.
//
// Sign convention for the pressure load (Wriggers 4.144 with our sign
// choice from BoundarySpec::PressureBc):
//
//     f^A = - p * N_A(xi) * n_outward * w_xi               summed over GPs
//
// A POSITIVE pressure pushes INTO the body (along -n_outward), so the
// resulting nodal force is along +interior. For an edge of a Quad4 with
// the element above it, p > 0 produces an upward (+y) force as expected.
class Line2Surface : public SurfaceElementBase<2, 1, 2> {
public:
	// Build a Line2Surface with the given 1D quadrature rule. The two node
	// ids must be passed in the outward-CCW order documented above.
	Line2Surface(
		const std::array<int, 2>& nodeIds,
		const Quadrature& quadrature);

	// Compute the pressure-induced nodal force; see SurfaceElement.h for
	// the full contract. fLocal is sized to 4 (= 2 nodes * 2 components),
	// laid out as fLocal(2*A + i).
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
