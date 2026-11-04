#pragma once

#include <cassert>
#include <memory>
#include <optional>
#include <utility>

#include "core/types.h"
#include "material/material_state.h"

// Persistent per-integration-point container, parameterized by element shape.
//
// Owns four kinds of data:
//   1. Parent-coordinate location (xi) and integration weight, copied from
//      the quadrature rule at element construction.
//   2. Cached shape-function values at xi: N (NumNodes x 1) and dN/dxi
//      (NumNodes x Dim). Shape functions are constant in the reference
//      element, so evaluating them once per Gauss point at element
//      construction and reusing them every step saves redundant work in
//      multi-point rules.
//   3. Cached reference-frame kinematics at xi: dN/dX (reference-space
//      shape derivatives, NumNodes x Dim) and det(J_e) (reference Jacobian
//      determinant). Filled once via setReferenceCache from
//      ElementBase::initializeReferenceCache, after the owning element has
//      been added to a Mesh and the reference coordinates X0 are known.
//
//      *** Total Lagrangian invariant ***
//      The reference configuration X0 is assumed FIXED for the lifetime of
//      the Mesh. The cache becomes stale on any change to X0 (adaptive
//      remeshing, ALE / updated-Lagrangian frame); future formulations that
//      need a moving reference must invalidate / rebuild the cache per step
//      instead of using these accessors blindly.
//   4. A MaterialState holding history variables specific to the material
//      model (empty for hyperelastic models, populated for plasticity /
//      damage / etc.).
//
// All shape and kinematic storage is fixed-size (Eigen::Matrix with
// compile-time dimensions) so the compiler can keep it in registers and
// auto-vectorize the kinematic pipeline. Element-shape genericness comes
// from the <NumNodes, Dim> template parameters, not from runtime size
// flexibility.
//
// One instance per element integration point. Lifetime is tied to the
// owning Element.
template <int NumNodes, int Dim>
class GaussPoint {
public:
	using NMat  = Eigen::Matrix<double, NumNodes, 1>;
	using DnMat = Eigen::Matrix<double, NumNodes, Dim>;

	// Build from quadrature data. Shape cache and material state are filled
	// in later by the owning element (initializeShapeCache, attachState).
	GaussPoint(Vector3d xi, double weight)
		: xi_(std::move(xi)), weight_(weight)
	{
	}

	// Parent-space coordinates of this integration point. For a 2D rule the
	// third component is zero.
	const Vector3d& xi() const { return xi_; }

	// Integration weight from the quadrature rule.
	double weight() const { return weight_; }

	// Cached shape function values N_I(xi).
	const NMat& N() const { return N_; }

	// Cached shape function derivatives at xi.
	//   row I    -> shape function N_I
	//   column j -> parent-coordinate component xi_j
	//   entry (I, j) = dN_I/dxi_j
	const DnMat& dNdxi() const { return dNdxi_; }

	// Populate the shape-function cache; called once per element by
	// ElementBase::initializeGaussPointShapeValues.
	void setShapeCache(NMat N, DnMat dNdxi) {
		N_     = std::move(N);
		dNdxi_ = std::move(dNdxi);
	}

	// Reference-space shape derivatives at xi:
	//   dNdX(I, j) = dN_I / dX_j
	// Available only after setReferenceCache; aborts via assert otherwise.
	const DnMat& dNdX() const {
		assert(referenceCacheSet_
			&& "GaussPoint::dNdX() called before setReferenceCache()");
		return dNdX_;
	}

	// Determinant of the reference Jacobian J_e = X_ref^T dN/dxi at xi
	// (Wriggers 4.35 / 4.45). Used as the reference-volume integration
	// weight in Total Lagrangian (Wriggers 4.97). Available only after
	// setReferenceCache.
	double detJe() const {
		assert(referenceCacheSet_
			&& "GaussPoint::detJe() called before setReferenceCache()");
		return detJe_;
	}

	// Populate the reference-frame cache (dN/dX, det J_e). Called once per
	// element by ElementBase::initializeReferenceCache, after X0 is known.
	// Aborts if called twice on the same point — the cache is strictly
	// write-once for the Total Lagrangian invariant.
	void setReferenceCache(DnMat dNdX, double detJe) {
		assert(!referenceCacheSet_
			&& "GaussPoint::setReferenceCache called twice — the reference "
			   "configuration is invariant in Total Lagrangian");
		dNdX_  = std::move(dNdX);
		detJe_ = detJe;
		referenceCacheSet_ = true;
	}

	// Local material-axis triad Q = [e1 | e2 | e3] at this point, in global
	// coordinates, or empty for an isotropically-oriented (default) point.
	// Set once by ElementBase::setOrientation from a MaterialOrientation
	// field after the reference cache is built; constant thereafter under
	// the Total Lagrangian invariant. When empty, the element runs the
	// constitutive law directly in the global frame (zero extra FLOPs).
	const std::optional<Matrix3d>& orientation() const { return orientation_; }

	// Store the per-point material-axis triad. Called once per element by
	// ElementBase::setOrientation.
	void setOrientation(Matrix3d Q) { orientation_ = std::move(Q); }

	// Attach a freshly created material state. Called once per element at
	// Element::attachMaterial time. Replaces any previously attached state.
	void attachState(std::unique_ptr<MaterialState> state) {
		state_ = std::move(state);
	}

	// Mutable access to the material state (history variables). Non-const
	// because material laws update history during stress evaluation.
	MaterialState& state() {
		assert(state_ && "GaussPoint::state() called before attachState()");
		return *state_;
	}

	// Const access, when only reading is needed.
	const MaterialState& state() const {
		assert(state_ && "GaussPoint::state() called before attachState()");
		return *state_;
	}

private:
	// Parent-space coordinates (constant after construction).
	Vector3d xi_;

	// Integration weight (constant after construction).
	double weight_;

	// Shape function values N_I(xi). Default-initialized; populated by
	// setShapeCache from ElementBase::initializeGaussPointShapeValues.
	NMat N_;

	// Shape function derivatives at xi (NumNodes x Dim).
	DnMat dNdxi_;

	// Reference-frame cache (set by setReferenceCache). Constant under the
	// fixed-reference invariant documented at the top of this file.
	DnMat  dNdX_;
	double detJe_ = 0.0;
	bool   referenceCacheSet_ = false;

	// Local material-axis triad (set by setOrientation). Empty => global
	// frame; the element skips all rotation work.
	std::optional<Matrix3d> orientation_;

	// History variables owned by this point.
	std::unique_ptr<MaterialState> state_;
};
