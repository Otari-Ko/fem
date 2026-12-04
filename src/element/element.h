#pragma once

#include <memory>
#include <stdexcept>
#include <vector>

#include "core/types.h"
#include "material/material_model.h"
#include "material/material_state.h"
#include "quadrature/quadrature.h"
#include "surface/surface_element.h"

class MaterialOrientation;

// Polymorphic element interface — the only handle the rest of the solver
// (Mesh, Assembler, Solver, output system, BCs, nonlocal averager) has on
// individual elements. Element is intentionally *thin*: it exposes shape-
// independent queries and the few high-level kinematic / constitutive
// operations the surrounding code calls into.
//
// Concrete elements (Quad4, Hex8, Tri3, Tet4, ...) do not derive from
// Element directly; they derive from the templated ElementBase<NumNodes,
// Dim> (see element_base.h). ElementBase owns the shape-typed storage
// (GaussPoint<NumNodes, Dim>, fixed-size Xref / nodeIds matrices) so the
// hot kinematic loops can run on stack-allocated, fully-typed Eigen
// matrices and be auto-vectorized by the compiler. Element itself never
// names the shape parameters, so heterogeneous meshes (Quad4 + Tri3 in
// the same Mesh, etc.) compose through the polymorphic interface.
//
// **Material is owned by the element.** Each element keeps a
// std::shared_ptr<MaterialModel> and reads its constitutive law / density
// via material(). The assignment is done once at Mesh construction time
// (single-material mesh) or per-physical-group (future multi-material
// support). Compute methods therefore do NOT take a material parameter —
// the element looks up its own material in the inner loop. This is what
// lets a single Mesh hold Quad4-rubber elements alongside Quad4-steel
// elements with no signature changes elsewhere.
//
// Per-Gauss-point access (gaussPointReferencePosition, gaussPointState) is
// part of this base interface so that systems which need to walk every GP
// in the mesh — VTU per-GP output, nonlocal damage delocalization
// (Wriggers 3.182, Iter 4) — can do so through Element* without ever
// needing the templated GaussPoint type.
class Element {
public:
	virtual ~Element() = default;

	// --- Shape-independent queries -----------------------------------------

	// Number of nodes per element (constant for a given element type).
	virtual int numNodes() const = 0;

	// Spatial dimension: 2 for planar elements, 3 for volumetric elements.
	virtual int dim() const = 0;

	// Number of integration points owned by this element.
	virtual int numGaussPoints() const = 0;

	// Reference shape gradients and weights at an integration point for diagnostics.
	virtual MatrixXd referenceGradients(int) const {
		throw std::logic_error("Element does not provide reference gradients for stability checks");
	}
	virtual VectorXd shapeValues(int) const {
		throw std::logic_error("Element does not provide shape values for axisymmetric stability checks");
	}

	// Global node indices (size numNodes, in parent-space node order).
	virtual const std::vector<int>& nodeIds() const = 0;

	// The constitutive model attached to this element. Aborts if no
	// material has been set yet (call setMaterial first).
	virtual const MaterialModel& material() const = 0;

	// Reference-configuration physical position of integration point gpIdx:
	//   X(xi_g) = sum_I N_I(xi_g) X_I.
	// Returned padded to length 3 so 2D and 3D elements share a uniform
	// accessor (the third component is zero in 2D).
	//
	// Used by:
	//   - VTU per-Gauss-point output (visualizing internal variables).
	//   - Nonlocal damage averager at setup time, to build the GP-to-GP
	//     neighbor list (the reference configuration is fixed, so the
	//     neighbor list is built once and reused).
	virtual Vector3d gaussPointReferencePosition(int gpIdx) const = 0;

	// Material state at integration point gpIdx (mutable, since material
	// laws update history during stress evaluation, and the nonlocal
	// averager writes back delocalized damage).
	virtual MaterialState&       gaussPointState(int gpIdx)       = 0;
	virtual const MaterialState& gaussPointState(int gpIdx) const = 0;

	// --- Kinematic / constitutive operations -------------------------------

	// Compute this element's contribution to the global internal force.
	// Loops over all integration points and mutates each GP's material
	// state. Output fIntLocal is resized to numNodes*dim and set (not added).
	// The element uses its own material (set via setMaterial).
	//
	// `dt` is forwarded verbatim to MaterialModel::computeStressPk2nd; it
	// drives the internal-variable update for rate-dependent / history-
	// dependent laws (MCT adapter, future viscoelastic / damage models).
	// Hyperelastic materials ignore it. Pass the solver's current step
	// size from the assembler call site.
	virtual void computeInternalForce(
		const VectorXd& X0,
		const VectorXd& u,
		double dt,
		VectorXd& fIntLocal) = 0;

	// Compute this element's contribution to the diagonal lumped mass.
	// `density` is the body's reference mass density (kg/m^3 in SI),
	// supplied by the caller (Mesh-level scalar). Output mLocal is resized
	// to numNodes*dim and set (not added).
	//
	// Uses HRZ (Hinton-Rock-Zienkiewicz) diagonal-scaling lumping, the
	// "special lumping" method described in Wriggers (4.61), p.127:
	//
	//   m_I     = integral rho * N_I^2 dV           (consistent diagonal)
	//   M_e     = integral rho dV                   (total element mass)
	//   theta_e = M_e / sum_I m_I
	//   M_II    = theta_e * m_I                     (lumped entry)
	//
	// The scaling guarantees that the per-element total mass is preserved
	// (sum of M_II equals M_e).
	virtual void computeLumpedMass(
		const VectorXd& X0,
		double density,
		VectorXd& mLocal) const = 0;

	// Volume-weighted average of the Cauchy stress T over the element:
	//
	//   T_avg = ( sum_p T_p * dV0_p ) / ( sum_p dV0_p )
	//
	// Each T_p is read from the per-Gauss-point cache MaterialState::T_cauchy,
	// which is populated by computeInternalForce at the same moment the
	// material law was queried (T = (1/J) F Pk2nd F^T, Wriggers 3.83). For
	// 1-pt integration this degenerates to the single GP's T; for full
	// integration it is the proper integral mean. dV0_p includes any
	// problem-specific factors (e.g. 2*pi*X_1 in axisymmetry).
	//
	// This is a pure cache read — no material call, no F recomputation,
	// no perturbation of per-GP history. Safe to invoke from output /
	// post-processing (CauchyStressField, VonMisesField, ...) any number
	// of times per step.
	//
	// Snapshot contract: callers MUST invoke this only after
	// computeInternalForce has run at the current u — otherwise the cache
	// either still holds the previous step's stress or is zero-initialised
	// (immediately after Mesh build). The explicit-CD solver guarantees
	// this ordering by firing observers strictly after the per-step
	// assembleInternalForce call (see Solver::run). u and X0 are accepted
	// for interface symmetry with other Element methods but are unused on
	// the cache-read path.
	//
	// The method is non-const because some derived classes might mutate
	// scratchpad state in the future; current implementations are pure
	// reads.
	virtual Matrix3d computeAverageCauchyStress(
		const VectorXd& X0,
		const VectorXd& u) = 0;

	// Volume-weighted average of the per-GP Odquist parameter (accumulated
	// plastic strain) over the element:
	//
	//   kappa_avg = ( sum_p kappa_p * dV0_p ) / ( sum_p dV0_p )
	//
	// Each kappa_p is read from the per-Gauss-point cache
	// MaterialState::odqvist, populated during computeInternalForce when the
	// material law was invoked (MctAdapter writes it; non-plastic materials
	// leave the cache at 0). dV0_p uses the same problem-specific weighting
	// as computeAverageCauchyStress (e.g. axisymmetric 2*pi*X_1 in Quad4).
	//
	// Pure cache read — no material call, no F recomputation, no perturbation
	// of per-GP history. Snapshot-contract identical to
	// computeAverageCauchyStress: must run only after computeInternalForce
	// has finished at the current u.
	virtual double computeAverageOdqvist(
		const VectorXd& X0,
		const VectorXd& u) = 0;

	// --- Surface fabric ----------------------------------------------------

	// Number of locally indexed surface entities — edges for a 2D volume
	// element, faces for a 3D volume element. 4 for Quad4, 6 for Hex8.
	// localFaceId in [0, numLocalFaces()) is the canonical face index used
	// throughout the project — same index used by gmsh_reader::buildFaceMap
	// when matching boundary elements to their parent volume face.
	virtual int numLocalFaces() const = 0;

	// Construct a SurfaceElement that represents this volume element's
	// localFaceId-th face, integrated with the supplied surface quadrature
	// rule. Used by the pressure-BC pipeline (compile_bcs / PressureLoadGroup).
	//
	// The returned SurfaceElement owns its own copy of the face's global
	// node ids — laid out in the outward-CCW order encoded by the volume
	// element's FACE_NODES / EDGE_NODES table — so that the cross product
	// (3D) or 90-deg-CW tangent rotation (2D) used inside the SurfaceElement
	// produces the OUTWARD normal. The volume element keeps no reference
	// to the surface and the surface keeps no reference to the volume
	// (independent lifetimes — see SurfaceElement header for rationale).
	//
	// const, fabric-only: this method must NOT touch material state, GP
	// caches, or any mutable element member. Multiple SurfaceElements may
	// be made from the same volume element on different faces — e.g. when a
	// Hex8 in a corner has three free faces, all loaded by pressure.
	//
	// `surfaceQuadrature.dim` must match the parametric dimension of the
	// face (1 for an edge of a 2D volume, 2 for a face of a 3D volume).
	virtual std::unique_ptr<SurfaceElement> makeSurfaceElement(
		int localFaceId,
		const Quadrature& surfaceQuadrature) const = 0;

	// --- Lifecycle ---------------------------------------------------------

	// Bind the element to a constitutive model. Replaces any previously
	// attached material AND its per-Gauss-point MaterialState (so the
	// element starts with fresh history under the new model). Called once
	// per element by the Mesh — either at construction (single-material
	// case) or per-physical-group (multi-material case, via
	// assignMaterials() at a later integration point).
	virtual void setMaterial(std::shared_ptr<MaterialModel> material) = 0;

	// Attach a material-axis orientation field to this element. For each
	// owned Gauss point, evaluates the field at the point's reference
	// position and caches the resulting local triad Q = [e1 | e2 | e3]
	// (see MaterialOrientation / GaussPoint). With a field attached,
	// computeInternalForce evaluates the constitutive law in the local
	// frame (F_loc = Q^T F Q, Pk2nd_global = Q Pk2nd_loc Q^T); without
	// one, it runs directly in the global frame.
	//
	// Must be called AFTER initializeReferenceCache — Q depends on the
	// per-GP reference positions, which require the reference cache. The
	// field is a geometric property of the region, evaluated once and
	// frozen under the Total Lagrangian invariant. Passing null is a no-op.
	virtual void setOrientation(
		std::shared_ptr<const MaterialOrientation> orientation) = 0;

	// Fill the reference-frame cache (dN/dX, det J_e) on every owned
	// GaussPoint, plus the element-level Xref matrix used by the
	// gaussPointReferencePosition accessor and by the kinematic pipeline.
	// Called once per element by the Mesh constructor, after setMaterial.
	//
	// *** Total Lagrangian invariant ***
	// Once filled, the cache is treated as immutable: every later
	// computeInternalForce / computeAverageCauchyStress / computeLumpedMass
	// call reads dN/dX and det J_e from the cache instead of rebuilding
	// them from X0 each step. This is sound because the reference
	// configuration is fixed for the lifetime of the Mesh — see the
	// GaussPoint header for the implications when a future element kind
	// needs a moving reference (ALE / Eulerian, e.g. for the fluid side
	// of an FSI problem).
	virtual void initializeReferenceCache(const VectorXd& X0) = 0;
};
