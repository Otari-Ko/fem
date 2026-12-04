#include "mesh/mesh.h"

#include <algorithm>
#include <cassert>
#include <stdexcept>
#include <utility>

Mesh::Mesh(
	int dim,
	VectorXd refCoords,
	std::vector<std::unique_ptr<Element>> elements,
	std::shared_ptr<MaterialModel> material,
	std::optional<double> density)
	: dim_(dim),
	  X0_(std::move(refCoords)),
	  elements_(std::move(elements)),
	  density_(density)
{
	assert(dim_ == 2 || dim_ == 3);
	assert(X0_.size() % dim_ == 0);
	assert(material && "Mesh: null material");
	assert((!density_ || *density_ > 0.0) && "Mesh: density must be positive when supplied");

	u_ = VectorXd::Zero(X0_.size());
	v_ = VectorXd::Zero(X0_.size());
	a_ = VectorXd::Zero(X0_.size());

	// Single-material constructor: the model goes into the registry once
	// and is bound to every element. setMaterial also seeds each Gauss
	// point with a fresh MaterialState. After that, the reference-frame
	// cache (dN/dX, det J_e) is filled exactly once and treated as
	// immutable thereafter — see Element::initializeReferenceCache and
	// the GaussPoint header for the Total Lagrangian invariant.
	materials_.push_back(std::move(material));
	materialIndexPerElement_.assign(elements_.size(), 0);
	for (auto& elem : elements_) {
		assert(elem->dim() == dim_);
		elem->setMaterial(materials_.front());
		elem->initializeReferenceCache(X0_);
	}
}

Mesh::Mesh(
	int dim,
	VectorXd refCoords,
	std::vector<std::unique_ptr<Element>> elements,
	std::vector<std::shared_ptr<MaterialModel>> materials,
	std::vector<int> materialIndexPerElement,
	std::optional<double> density,
	std::vector<std::string> regionNames)
	: dim_(dim),
	  X0_(std::move(refCoords)),
	  elements_(std::move(elements)),
	  materials_(std::move(materials)),
	  materialIndexPerElement_(std::move(materialIndexPerElement)),
	  regionNames_(std::move(regionNames)),
	  density_(density)
{
	assert(dim_ == 2 || dim_ == 3);
	assert(X0_.size() % dim_ == 0);
	assert(!materials_.empty() && "Mesh: material registry is empty");
	assert((!density_ || *density_ > 0.0) && "Mesh: density must be positive when supplied");
	assert(materialIndexPerElement_.size() == elements_.size()
		&& "Mesh: materialIndexPerElement must be parallel to elements");
	assert(regionNames_.empty() || regionNames_.size() == materials_.size());

	u_ = VectorXd::Zero(X0_.size());
	v_ = VectorXd::Zero(X0_.size());
	a_ = VectorXd::Zero(X0_.size());

	// Bind each element to its assigned material from the registry, then
	// seed the per-Gauss-point reference cache. Same invariants as the
	// single-material ctor: setMaterial creates fresh MaterialStates on
	// every GP, and the reference cache is filled exactly once
	// (Total Lagrangian invariant — see Element::initializeReferenceCache).
	for (auto& m : materials_) {
		assert(m && "Mesh: null material in registry");
	}
	for (std::size_t e = 0; e < elements_.size(); ++e) {
		const int mi = materialIndexPerElement_[e];
		assert(mi >= 0 && static_cast<std::size_t>(mi) < materials_.size()
			&& "Mesh: material index out of range");
		Element& elem = *elements_[e];
		assert(elem.dim() == dim_);
		elem.setMaterial(materials_[mi]);
		elem.initializeReferenceCache(X0_);
	}
}

void Mesh::addNodeSet(const std::string& name, std::vector<int> nodeIds)
{
	nodeSets_[name] = std::move(nodeIds);
}

const std::vector<int>& Mesh::nodeSet(const std::string& name) const
{
	auto it = nodeSets_.find(name);
	if (it == nodeSets_.end()) {
		throw std::out_of_range("Mesh: unknown node set '" + name + "'");
	}
	return it->second;
}

bool Mesh::hasNodeSet(const std::string& name) const
{
	return nodeSets_.find(name) != nodeSets_.end();
}

void Mesh::addFacetSet(const std::string& name, std::vector<Facet> facets)
{
	facetSets_[name] = std::move(facets);
}

const std::vector<Facet>& Mesh::facetSet(const std::string& name) const
{
	auto it = facetSets_.find(name);
	if (it == facetSets_.end()) {
		throw std::out_of_range("Mesh: unknown facet set '" + name + "'");
	}
	return it->second;
}

bool Mesh::hasFacetSet(const std::string& name) const
{
	return facetSets_.find(name) != facetSets_.end();
}

void Mesh::setNodeTags(std::vector<int> tags)
{
	if (std::ssize(tags) != numNodes()) throw std::invalid_argument("Mesh node tag count mismatch");
	nodeTags_ = std::move(tags);
}

std::optional<int> Mesh::indexForNodeTag(int tag) const
{
	const auto it = std::find(nodeTags_.begin(), nodeTags_.end(), tag);
	if (it == nodeTags_.end()) return {};
	return static_cast<int>(it - nodeTags_.begin());
}
