#pragma once

#include <cassert>
#include <utility>
#include <vector>

#include "core/types.h"
#include "element/element.h"
#include "material/material_model.h"
#include "material/material_orientation.h"
#include "material/material_state.h"
#include "quadrature/gauss_point.h"
#include "quadrature/quadrature.h"

// Templated base for concrete elements. Each shape — Quad4 (NumNodes=4,
// Dim=2), Hex8 (NumNodes=8, Dim=3), Tri3 / Tet4 — derives
// from a specific instantiation. ElementBase owns the shape-typed
// storage and provides shape-independent behaviour exposed through the
// non-templated Element interface.
//
// Why a templated layer instead of a plain Element with dynamic-size
// Eigen members:
//
//   - GaussPoint<NumNodes, Dim> stores N (NumNodes x 1), dN/dxi
//     (NumNodes x Dim), dN/dX (NumNodes x Dim) as fixed-size Eigen
//     matrices. They live inline inside the GP (no heap allocation),
//     and the compiler unrolls / vectorizes the kinematic pipeline
//     using the compile-time sizes.
//   - The local Xref matrix that every kinematic method needs (NumNodes
//     x Dim, populated at initializeReferenceCache time and constant
//     thereafter under the Total Lagrangian invariant) is also kept as
//     a fixed-size member here, so derived classes never re-build it
//     from X0 in the inner loop.
//
// Adding a new element shape is one line of inheritance plus the four
// concrete methods (computeShape, computeInternalForce, computeLumpedMass,
// computeAverageCauchyStress). All polymorphic plumbing — node-id
// queries, GP iteration, material attachment, reference-cache build —
// is provided by ElementBase.
template <int NumNodes, int Dim>
class ElementBase : public Element {
public:
	using GP    = GaussPoint<NumNodes, Dim>;
	using NMat  = typename GP::NMat;
	using DnMat = typename GP::DnMat;
	using XrefMat = Eigen::Matrix<double, NumNodes, Dim>;

	// --- Element-interface implementations (shape-independent) --------------

	int numNodes() const final { return NumNodes; }
	int dim()      const final { return Dim;      }

	int numGaussPoints() const final {
		return static_cast<int>(gaussPoints_.size());
	}

	MatrixXd referenceGradients(int gp) const final { return gaussPoints_.at(gp).dNdX(); }
	VectorXd shapeValues(int gp) const final { return gaussPoints_.at(gp).N(); }

	const std::vector<int>& nodeIds() const final { return nodeIds_; }

	// Reference-config position of GP gpIdx — see Element header. Padded
	// to length 3; the third component is zero in 2D.
	Vector3d gaussPointReferencePosition(int gpIdx) const final {
		assert(referenceCacheBuilt_
			&& "gaussPointReferencePosition called before "
			   "initializeReferenceCache");
		const GP& gp = gaussPoints_.at(gpIdx);
		Vector3d X = Vector3d::Zero();
		const NMat& N = gp.N();
		for (int I = 0; I < NumNodes; ++I) {
			for (int d = 0; d < Dim; ++d) {
				X(d) += N(I) * Xref_(I, d);
			}
		}
		return X;
	}

	MaterialState& gaussPointState(int gpIdx) final {
		return gaussPoints_.at(gpIdx).state();
	}
	const MaterialState& gaussPointState(int gpIdx) const final {
		return gaussPoints_.at(gpIdx).state();
	}

	const MaterialModel& material() const final {
		assert(material_
			&& "ElementBase::material() called before setMaterial()");
		return *material_;
	}

	// Bind the element to a constitutive model and seed every Gauss point
	// with a fresh MaterialState created by that model. Replaces any
	// previously attached material — useful when an analyst rebinds an
	// already-built mesh to a different model (per-group multi-material
	// assignment, parameter sweeps, etc.).
	void setMaterial(std::shared_ptr<MaterialModel> material) final {
		assert(material && "ElementBase::setMaterial: null material");
		material_ = std::move(material);
		for (auto& gp : gaussPoints_) {
			gp.attachState(material_->createState());
		}
	}

	// Evaluate the orientation field once per Gauss point and cache the
	// resulting local triad Q. Requires the reference cache (the GP
	// reference positions) to be built first. Null field => no-op (every
	// GP stays in the global frame). See Element::setOrientation.
	void setOrientation(
		std::shared_ptr<const MaterialOrientation> orientation) final {
		if (!orientation) {
			return;
		}
		assert(referenceCacheBuilt_
			&& "ElementBase::setOrientation called before "
			   "initializeReferenceCache — Q needs the GP reference position");
		orientation_ = std::move(orientation);
		for (int g = 0; g < numGaussPoints(); ++g) {
			const Vector3d Xgp = gaussPointReferencePosition(g);
			gaussPoints_[g].setOrientation(orientation_->frameAt(Xgp));
		}
	}

	// Fill Xref_ and the per-GP reference cache (dN/dX, det J_e) from X0.
	// Called once by the Mesh constructor; subsequent calls abort.
	//
	// NOT final: derived classes (Quad4, Hex8) extend this to add an
	// outward-face-normal sanity check using their own EDGE_NODES /
	// FACE_NODES tables. The override pattern is:
	//
	//   void Hex8::initializeReferenceCache(const VectorXd& X0) {
	//       ElementBase<8, 3>::initializeReferenceCache(X0);  // base work
	//       validateOutwardFaceNormals(X0);                   // topology check
	//   }
	void initializeReferenceCache(const VectorXd& X0) override {
		assert(!referenceCacheBuilt_
			&& "ElementBase::initializeReferenceCache called twice — the "
			   "reference configuration is invariant in Total Lagrangian");

		// Local reference-coordinate matrix (NumNodes x Dim).
		for (int I = 0; I < NumNodes; ++I) {
			int nId = nodeIds_[I];
			for (int d = 0; d < Dim; ++d) {
				Xref_(I, d) = X0(Dim * nId + d);
			}
		}

		for (auto& gp : gaussPoints_) {
			const DnMat& dNdxi = gp.dNdxi();

			// Reference Jacobian J_e = X_ref^T dN/dxi (Wriggers 4.35/4.45).
			Eigen::Matrix<double, Dim, Dim> Je =
				Xref_.transpose() * dNdxi;
			double detJe = Je.determinant();

			// Reference-space shape derivatives dN_I/dX = dN_I/dxi * J_e^{-1}
			// (Wriggers 4.10). dN/dX is what every later kinematic step
			// consumes — caching it directly skips one matrix product and
			// one inverse per Gauss point per step.
			DnMat dNdX = dNdxi * Je.inverse();

			gp.setReferenceCache(std::move(dNdX), detJe);
		}

		referenceCacheBuilt_ = true;
	}

	// --- Templated accessors used by derived classes -----------------------

	// Cached element-local reference coordinates (NumNodes x Dim), valid
	// after initializeReferenceCache has run.
	const XrefMat& Xref() const {
		assert(referenceCacheBuilt_
			&& "ElementBase::Xref() called before initializeReferenceCache");
		return Xref_;
	}

	// Mutable / const access to the typed integration points. Internal to
	// the element family; external code goes through Element's polymorphic
	// per-GP accessors instead.
	std::vector<GP>&       gaussPoints()       { return gaussPoints_; }
	const std::vector<GP>& gaussPoints() const { return gaussPoints_; }

protected:
	// Build connectivity and create empty GaussPoints by unpacking the
	// supplied quadrature rule. Derived classes must call
	// initializeGaussPointShapeValues() at the end of their constructor so
	// the GPs receive their shape-function cache (virtual dispatch only
	// works after the derived object is fully constructed).
	//
	// The Quadrature reference is used only inside this constructor;
	// nothing is stored afterwards.
	ElementBase(std::vector<int> nodeIds, const Quadrature& quadrature)
		: nodeIds_(std::move(nodeIds))
	{
		assert(static_cast<int>(nodeIds_.size()) == NumNodes
			&& "ElementBase: nodeIds count must match NumNodes");
		assert(quadrature.dim == Dim
			&& "ElementBase: quadrature.dim must match the element's Dim");

		gaussPoints_.reserve(quadrature.points.size());
		for (const auto& p : quadrature.points) {
			gaussPoints_.emplace_back(p.xi, p.weight);
		}
	}

	// Compute shape functions and their parent-coordinate derivatives at a
	// given parent-space point xi. Each derived class supplies its own
	// concrete shape functions in the natively-typed (NMat, DnMat)
	// signature; the templated machinery above (initializeGaussPointShapeValues)
	// dispatches to it via this virtual.
	virtual void computeShape(
		const Vector3d& xi,
		NMat& N,
		DnMat& dNdxi) const = 0;

	// Fill each owned GaussPoint's shape cache by calling computeShape at
	// its parent coordinates. Must be invoked from the derived ctor.
	void initializeGaussPointShapeValues() {
		for (auto& gp : gaussPoints_) {
			NMat N;
			DnMat dNdxi;
			computeShape(gp.xi(), N, dNdxi);
			gp.setShapeCache(std::move(N), std::move(dNdxi));
		}
	}

	// Element topology — constant after construction.
	std::vector<int> nodeIds_;

	// Owned integration points. Size == quadrature.points.size() at build.
	std::vector<GP> gaussPoints_;

	// Constitutive model attached to this element. shared_ptr because the
	// same model is typically shared by many elements (one global Mesh
	// material, or one material per physical group). Null until setMaterial.
	std::shared_ptr<MaterialModel> material_;

	// Material-axis orientation field bound to this element, or null for an
	// isotropically-oriented (global-frame) element. The per-GP triads Q
	// are cached on the GaussPoints; this pointer is kept only to own the
	// field's lifetime and document that the element is oriented.
	std::shared_ptr<const MaterialOrientation> orientation_;

	// Cached element-local reference coordinates, populated by
	// initializeReferenceCache. Constant under the Total Lagrangian
	// invariant.
	XrefMat Xref_ = XrefMat::Zero();
	bool    referenceCacheBuilt_ = false;
};
