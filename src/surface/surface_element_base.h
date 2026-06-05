#pragma once

#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>

#include <Eigen/Dense>

#include "core/types.h"
#include "quadrature/quadrature.h"
#include "surface/surface_element.h"

// Templated base for concrete surface elements (Line2Surface,
// Quad4Surface, ...). Mirrors ElementBase<NumNodes, Dim> but with three
// independent shape parameters:
//
//   NumNodes — number of nodes on the surface (2 for Line2, 4 for Quad4Surface).
//   ParamDim — dimension of the parametric domain on which the surface is
//              integrated (1 for an edge, 2 for a face).
//   SpaceDim — dimension of the embedding mesh space (2 for an edge in a
//              planar mesh, 3 for a face in a 3D mesh, also 3 for an
//              axisymmetric edge embedded in the (X_1, X_2)-plane viewed
//              as a degenerate 3D problem — in practice axisymmetric uses
//              SpaceDim = 2 with an extra 2*pi*X_1 multiplier inside the
//              concrete class).
//
// The base owns the shape-typed Gauss-point storage (parametric
// coordinates, weights, cached N, dN/dxi) and the node-id vector. It does
// NOT cache reference-frame quantities (dN/dX, det J_e) — the surface
// kinematics are FOLLOWER and the entire geometric pipeline is recomputed
// in the deformed configuration every step.
//
// Adding a new surface kind is one inheritance line plus the concrete
// evaluateShape and computePressureForce methods. Polymorphic plumbing
// (numNodes, spaceDim, nodeIds, GP iteration) is provided here.
template <int NumNodes, int ParamDim, int SpaceDim>
class SurfaceElementBase : public SurfaceElement {
public:
	using NMat  = Eigen::Matrix<double, NumNodes, 1>;
	using DnMat = Eigen::Matrix<double, NumNodes, ParamDim>;
	using XMat  = Eigen::Matrix<double, NumNodes, SpaceDim>;

	int numNodes() const final { return NumNodes; }
	int spaceDim() const final { return SpaceDim; }

	const std::vector<int>& nodeIds() const final { return nodeIds_; }

protected:
	// Persistent per-Gauss-point data on the surface. Holds only the
	// parent-domain quantities (xi, weight, cached N, dN/dxi) — the deformed
	// jacobian and outward normal are recomputed every pressure-force call.
	struct SurfaceGaussPoint {
		Vector3d xi;       // parametric coords; unused components are zero
		double   weight;   // quadrature weight on the parent domain
		NMat     N;        // cached N_I(xi)
		DnMat    dNdxi;    // cached dN_I/dxi_j(xi)
	};

	// Build connectivity and create empty Gauss points by unpacking the
	// supplied parametric quadrature rule. Derived classes must call
	// initializeShapeCache() at the end of their constructor — virtual
	// dispatch only resolves to the derived evaluateShape() once the object
	// has been fully constructed.
	SurfaceElementBase(std::vector<int> nodeIds, const Quadrature& quadrature)
		: nodeIds_(std::move(nodeIds))
	{
		assert(static_cast<int>(nodeIds_.size()) == NumNodes
			&& "SurfaceElementBase: nodeIds count must match NumNodes");
		assert(quadrature.dim == ParamDim
			&& "SurfaceElementBase: quadrature.dim must match ParamDim");

		gaussPoints_.reserve(quadrature.points.size());
		for (const auto& p : quadrature.points) {
			SurfaceGaussPoint gp;
			gp.xi     = p.xi;
			gp.weight = p.weight;
			// N and dNdxi are filled by initializeShapeCache from the
			// derived class's evaluateShape().
			gaussPoints_.push_back(gp);
		}
	}

	// Evaluate shape functions and dN/dxi at an arbitrary parametric point.
	// Each derived surface kind supplies its own concrete shape functions in
	// the natively-typed (NMat, DnMat) signature.
	virtual void evaluateShape(
		const Vector3d& xi,
		NMat& N,
		DnMat& dNdxi) const = 0;

	// Fill each Gauss point's shape cache by calling evaluateShape at its
	// parent coordinates. Must be invoked from the derived ctor.
	void initializeShapeCache() {
		for (auto& gp : gaussPoints_) {
			evaluateShape(gp.xi, gp.N, gp.dNdxi);
		}
	}

	// Materialize the current nodal coordinates of this surface as a
	// (NumNodes x SpaceDim) matrix. Reads the global X0 + u vectors and
	// pulls only the SpaceDim components of each nodeIds_ entry. Used by
	// every concrete computePressureForce in the inner loop.
	XMat extractCurrentCoords(
		const VectorXd& X0,
		const VectorXd& u) const
	{
		XMat xcur;
		for (int I = 0; I < NumNodes; ++I) {
			int nId = nodeIds_[I];
			for (int d = 0; d < SpaceDim; ++d) {
				xcur(I, d) = X0(SpaceDim * nId + d) + u(SpaceDim * nId + d);
			}
		}
		return xcur;
	}

	// Surface topology — constant after construction.
	std::vector<int> nodeIds_;

	// Owned Gauss points on the parent domain.
	std::vector<SurfaceGaussPoint> gaussPoints_;
};
