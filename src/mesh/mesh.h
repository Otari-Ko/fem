#pragma once

#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "core/types.h"
#include "element/element.h"
#include "material/material_model.h"

// One face of a volume element, identified by its parent element id and the
// element-local face index. Used to build pressure / surface-traction BCs
// without copying nodal coordinates: the parent element knows how to compute
// the deformed normal and integration weights from its current state.
struct Facet {
	int elemId;
	int localFaceId;
};

// Mesh container.
//
// Responsibilities:
//   - Own the reference coordinates X0 and the kinematic state (u, v, a).
//   - Own the element objects.
//   - Hold a registry of MaterialModel instances and bind each element to
//     one of them at construction time (creating their per-Gauss-point
//     material states). Material is element-owned (see Element header);
//     the Mesh just holds the shared_ptr's so they outlive every element.
//
// The mesh does NOT perform assembly — that is the Assembler's job.
// The mesh does NOT perform time stepping — that is the solver's job.
//
// **Multi-material readiness.** The single-material constructor below
// assigns one model to every element (the common case so far). When the
// gmsh reader is extended to expose per-element physical-group tags, a
// follow-up overload (or a free function `assignMaterials`) will set
// different materials on subsets of elements via Element::setMaterial.
// No changes to the present interface are needed for that — `materials_`
// is already a vector and Element::setMaterial is virtual.
class Mesh {
public:
	// Single-material constructor.
	//
	//   dim         — spatial dimension (2 or 3); must match all elements.
	//   refCoords   — flat reference coordinates, length dim * numNodes.
	//   elements    — owning list of elements; each element's nodeIds() must
	//                 index into refCoords.
	//   material    — constitutive law applied to every element. Stored in
	//                 the Mesh's material registry and propagated to each
	//                 element via Element::setMaterial.
	Mesh(int dim,
		VectorXd refCoords,
		std::vector<std::unique_ptr<Element>> elements,
		std::shared_ptr<MaterialModel> material,
		std::optional<double> density);

	// Multi-material constructor.
	//
	// Use this when the mesh contains regions with different constitutive
	// laws (e.g. rubber + steel + foam, one per Gmsh Physical Volume group).
	// Each element gets its own material from the registry, looked up by
	// index — the parallel array `materialIndexPerElement` tells the Mesh
	// which entry of `materials` to bind to which element.
	//
	//   materials                  — owning registry of distinct material
	//                                instances; every shared_ptr must be
	//                                non-null. The order is the convention
	//                                used by `materialIndexPerElement`.
	//   materialIndexPerElement    — size must equal `elements.size()`.
	//                                materialIndexPerElement[e] is the
	//                                index into `materials` for element e,
	//                                in [0, materials.size()).
	//
	// Aborts on size / range / null-pointer violations of those invariants.
	Mesh(int dim,
		VectorXd refCoords,
		std::vector<std::unique_ptr<Element>> elements,
		std::vector<std::shared_ptr<MaterialModel>> materials,
		std::vector<int> materialIndexPerElement,
		std::optional<double> density,
		std::vector<std::string> regionNames = {});

	// Region index of element e; zero for the homogeneous constructor.
	// Named regions use the same order as the material registry.
	int elementRegion(int e) const { return materialIndexPerElement_.at(e); }
	const std::vector<std::string>& regionNames() const { return regionNames_; }

	// Spatial dimension (2 or 3).
	int dim() const { return dim_; }

	// Number of mesh nodes.
	int64_t numNodes() const { return X0_.size() / dim_; }

	// Total number of global DOFs (= dim * numNodes).
	int64_t numDofs() const { return X0_.size(); }

	// Number of elements.
	int64_t numElements() const { return static_cast<int64_t>(elements_.size()); }

	// Reference nodal coordinates (flat, read-only).
	const VectorXd& X0() const { return X0_; }

	// Current nodal displacements (mutable reference; updated by the solver).
	VectorXd& u()  { return u_; }

	// Current nodal velocities (mutable reference; updated by the solver).
	VectorXd& v()  { return v_; }

	// Current nodal accelerations (mutable reference; updated by the solver).
	VectorXd& a()  { return a_; }

	// Read-only overloads for post-processing and I/O.
	const VectorXd& u() const { return u_; }
	const VectorXd& v() const { return v_; }
	const VectorXd& a() const { return a_; }

	// Mutable element list (Assembler calls non-const element methods).
	std::vector<std::unique_ptr<Element>>& elements() { return elements_; }

	// Read-only element list (VTK writer, queries).
	const std::vector<std::unique_ptr<Element>>& elements() const { return elements_; }

	// Material registry — every shared_ptr in here owns a MaterialModel
	// instance referenced by at least one element. In the single-material
	// case there is exactly one entry; with future per-physical-group
	// assignment there can be several. Lifetime of every material is tied
	// to the Mesh through these shared pointers.
	const std::vector<std::shared_ptr<MaterialModel>>& materials() const {
		return materials_;
	}

	// Reference mass density rho_0 (kg/m^3 in SI). A single global scalar
	// for the whole body; the lumped mass assembly multiplies by it once
	// per element. Per-region density would require an Element::setDensity
	// override path parallel to setMaterial; the present interface is the
	// simpler "uniform-density body" choice (see material_model.h for the
	// rationale that keeps density out of MaterialModel entirely).
	std::optional<double> density() const { return density_; }

	// Original Gmsh tags for node-level diagnostic reports (solver order).
	void setNodeTags(std::vector<int> tags);
	std::optional<int> indexForNodeTag(int tag) const;

	// Register / look up a named node set (used by Dirichlet and concentrated-
	// force BCs). Names follow the Gmsh "physical group" convention but can be
	// added programmatically too — the test suite uses this when no .msh file
	// is involved. Adding a set with a name that already exists overwrites the
	// previous value.
	void addNodeSet(const std::string& name, std::vector<int> nodeIds);
	const std::vector<int>& nodeSet(const std::string& name) const;
	bool hasNodeSet(const std::string& name) const;

	// Register / look up a named facet set (used by pressure BCs). Each Facet
	// references a parent volume element and the element-local face index.
	void addFacetSet(const std::string& name, std::vector<Facet> facets);
	const std::vector<Facet>& facetSet(const std::string& name) const;
	bool hasFacetSet(const std::string& name) const;

private:
	// Spatial dimension (2 or 3).
	int dim_;

	// Flat reference coordinates, length dim_ * numNodes.
	VectorXd X0_;

	// Flat nodal displacements, same layout as X0_.
	VectorXd u_;

	// Flat nodal velocities, same layout as X0_.
	VectorXd v_;

	// Flat nodal accelerations, same layout as X0_.
	VectorXd a_;

	// Owning list of elements. Each element owns its Gauss points.
	std::vector<std::unique_ptr<Element>> elements_;

	// Material registry. Always >= 1 entry after construction. The
	// single-material constructor pushes one material here and binds it
	// to every element via Element::setMaterial.
	std::vector<std::shared_ptr<MaterialModel>> materials_;
	std::vector<int> materialIndexPerElement_;
	std::vector<std::string> regionNames_;

	// Reference mass density. Single scalar — see density() accessor.
	std::optional<double> density_;
	std::vector<int> nodeTags_;

	// Named groups, populated by mesh readers (Gmsh) or by tests directly.
	// They are NOT used by the kinematic / constitutive pipeline — only by
	// the BC compilation step (see bc/compile_bcs.h) and post-processing.
	std::unordered_map<std::string, std::vector<int>> nodeSets_;
	std::unordered_map<std::string, std::vector<Facet>> facetSets_;
};
