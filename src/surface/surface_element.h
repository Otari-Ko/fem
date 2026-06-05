#pragma once

#include <vector>

#include "core/types.h"

// Polymorphic interface for a load-bearing surface (edge in 2D, face in 3D).
//
// SurfaceElement parallels the volume Element interface but with a different
// role: a SurfaceElement does NOT compute internal force or material state,
// only EXTERNAL force from a follower pressure load. It owns no Gauss-point
// material state, has no constitutive model, and does NOT use a Total
// Lagrangian reference cache — its kinematics are recomputed in the deformed
// configuration every step (follower load, Wriggers (4.142) / (4.136)).
//
// Lifecycle:
//   * Constructed by Element::makeSurfaceElement(localFaceId) when a
//     PressureBc is compiled against a Mesh's facet set. The volume element
//     supplies the node ids in an outward-CCW order encoded in its FACE_NODES
//     / EDGE_NODES table; the SurfaceElement copies them and from then on
//     lives independently.
//   * Owned by a PressureLoadGroup (see bc/pressure_load.h). The Assembler's
//     external-force pass walks the loads, calls computePressureForce on
//     each, and scatters the result into the global fExt.
//
// Why no parent-element back-pointer:
//   * Lifetime simplicity: the surface lives as long as its load group;
//     volume elements can be destroyed/rebuilt independently.
//   * The kinematics this object needs (current nodal coords) come from the
//     global X0 + u vectors, NOT from the parent element's GP cache.
class SurfaceElement {
public:
	virtual ~SurfaceElement() = default;

	// Number of nodes on this surface (constant for a given surface kind).
	virtual int numNodes() const = 0;

	// Spatial dimension of the surrounding mesh (2 for an edge in 2D, 3 for
	// a face in 3D). Equals the SpaceDim template parameter of the concrete
	// class. The output force layout is numNodes * spaceDim entries indexed
	// as spaceDim * A + i.
	virtual int spaceDim() const = 0;

	// Global node ids carried by this surface, in the outward-CCW order set
	// by the parent volume element's face/edge table.
	virtual const std::vector<int>& nodeIds() const = 0;

	// Compute this surface's contribution to the external nodal force from a
	// uniform follower pressure.
	//
	//   X0       — flat reference coordinates, length spaceDim * numMeshNodes.
	//   u        — flat current displacements, same layout as X0. The current
	//              configuration phi(X) = X + u is the only kinematic input.
	//   pressure — scalar pressure (Pa). Sign convention: positive value
	//              pushes INTO the body (the surface is loaded along -n_outward).
	//   fLocal   — output, resized to numNodes * spaceDim and SET (not added).
	//              Layout: fLocal(spaceDim * A + i) is the i-th component of
	//              the force on local node A.
	//
	// The force is recomputed from the deformed surface every call: the
	// outward normal direction and the surface jacobian both depend on u
	// (follower load — Wriggers (4.142)/(4.136)/(4.144)). There is NO
	// reference cache and NO Total Lagrangian invariant on this path.
	virtual void computePressureForce(
		const VectorXd& X0,
		const VectorXd& u,
		double pressure,
		VectorXd& fLocal) const = 0;
};
