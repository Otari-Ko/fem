#pragma once

#include <array>
#include <memory>

#include "core/types.h"
#include "element/element_base.h"
#include "element/hourglass_ganzenmueller.h"

// 8-node hexahedron, 3D.
//
// Node ordering in parent space (xi, eta, zeta) matches VTK cell type 12
// and Wriggers (4.40):
//   I = 0 : (-1, -1, -1)    I = 4 : (-1, -1, +1)
//   I = 1 : (+1, -1, -1)    I = 5 : (+1, -1, +1)
//   I = 2 : (+1, +1, -1)    I = 6 : (+1, +1, +1)
//   I = 3 : (-1, +1, -1)    I = 7 : (-1, +1, +1)
// Shape functions:
//   N_I = (1/8)(1 + xi_I xi)(1 + eta_I eta)(1 + zeta_I zeta).
//
// Inherits from ElementBase<8, 3>, which owns the shape-typed GaussPoint
// storage and the cached reference-coordinate matrix Xref. Hex8 itself
// only provides the shape functions and the kinematic / constitutive
// pipelines specific to this element family.
class Hex8 : public ElementBase<8, 3> {
public:
	// Hex8 has 6 faces. Face f connects local nodes FACE_NODES[f][0..3], in
	// the order required by Quad4Surface so that
	//   n_outward = phi,xi  x  phi,eta
	// (Wriggers 4.136) points AWAY from the element interior.
	//
	//   face 0:  zeta = -1   nodes (0, 3, 2, 1)   outward = -z
	//   face 1:  zeta = +1   nodes (4, 5, 6, 7)   outward = +z
	//   face 2:  eta  = -1   nodes (0, 1, 5, 4)   outward = -y
	//   face 3:  xi   = +1   nodes (1, 2, 6, 5)   outward = +x
	//   face 4:  eta  = +1   nodes (2, 3, 7, 6)   outward = +y
	//   face 5:  xi   = -1   nodes (3, 0, 4, 7)   outward = -x
	//
	// Face index assignment matches gmsh_reader::buildFaceMap (which imports
	// this table — single source of truth, see CLAUDE.md / Iter 3 plan).
	// Face 0 is the only face whose node order differs from the legacy
	// gmsh-reader table {0,1,2,3} (which gave INWARD normal); the other five
	// faces already had outward-CCW node ordering.
	static constexpr int NumLocalFaces = 6;
	static constexpr std::array<std::array<int, 4>, 6> FACE_NODES = {{
		{{0, 3, 2, 1}},
		{{4, 5, 6, 7}},
		{{0, 1, 5, 4}},
		{{1, 2, 6, 5}},
		{{2, 3, 7, 6}},
		{{3, 0, 4, 7}},
	}};
	// Build a Hex8 with the given quadrature rule (1-point reduced or
	// 2x2x2 full).
	//
	//   hourglassStiffness — penalty stiffness k_hg (Pa) for Ganzenmueller
	//     hourglass control. Applied only when the quadrature has a single
	//     point (reduced integration). Pass 0.0 to disable stabilization.
	Hex8(const std::array<int, 8>& nodeIds,
		const Quadrature& quadrature,
		double hourglassStiffness = 0.0);

	// Internal force via Pk1st-form direct contraction (Wriggers 3.99).
	// Uses the element's own material (via setMaterial). `dt` is forwarded
	// to the material — see Element::computeInternalForce.
	void computeInternalForce(
		const VectorXd& X0,
		const VectorXd& u,
		double dt,
		VectorXd& fIntLocal) override;

	// HRZ lumping — see Element::computeLumpedMass. Density is supplied
	// by the caller (Mesh-level scalar).
	void computeLumpedMass(
		const VectorXd& X0,
		double density,
		VectorXd& mLocal) const override;

	// Volume-weighted mean of the Cauchy stress over this element — read-
	// only with respect to material state (uses computeStressPk2ndProbe).
	Matrix3d computeAverageCauchyStress(
		const VectorXd& X0,
		const VectorXd& u) override;

	// Volume-weighted mean of the per-GP Odquist parameter — see Element
	// header. Pure cache read.
	double computeAverageOdqvist(
		const VectorXd& X0,
		const VectorXd& u) override;

	int numLocalFaces() const override { return NumLocalFaces; }

	// Build a Quad4Surface for face `localFaceId` (0..5). The four global
	// node ids are pulled from this element's nodeIds() in the order
	// FACE_NODES[localFaceId], which guarantees outward orientation under
	// the cross-product rule used by Quad4Surface.
	std::unique_ptr<SurfaceElement> makeSurfaceElement(
		int localFaceId,
		const Quadrature& surfaceQuadrature) const override;

	// Extends the base reference-cache build with a per-face outward-normal
	// sanity check (see Iter 3 plan / CLAUDE.md). Catches misordered
	// FACE_NODES entries and bad gmsh meshes with reversed hex orientation.
	void initializeReferenceCache(const VectorXd& X0) override;

protected:
	// Shape functions and dN/dxi at an arbitrary parent-space point.
	void computeShape(
		const Vector3d& xi,
		NMat& N,
		DnMat& dNdxi) const override;

private:
	// Ganzenmueller-style hourglass stabilizer. Non-null only when the
	// quadrature rule has a single point and hourglassStiffness > 0.
	std::unique_ptr<HourglassGanzenmueller<3, 8>> hourglassStab_;
};
