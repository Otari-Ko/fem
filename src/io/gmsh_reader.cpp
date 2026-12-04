#include "io/gmsh_reader.h"

#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "element/hex8.h"
#include "element/quad4.h"
#include "element/tet4.h"
#include "element/tri3.h"
#include "quadrature/quadrature_rules.h"

namespace {

constexpr int kGmshLine2 = 1;
constexpr int kGmshTri3  = 2;
constexpr int kGmshQuad4 = 3;
constexpr int kGmshTet4  = 4;
constexpr int kGmshHex8  = 5;

struct PhysicalName {
	int dim;
	int tag;
	std::string name;
};

// (entityDim, entityTag) -> physical-group tags applied to that entity.
using EntityPhysMap = std::map<std::pair<int, int>, std::vector<int>>;

struct VolumeElem {
	std::vector<int> nodeIdx;  // 0-based mesh indices
	int entityTag = 0;
};

struct BoundaryElem {
	std::vector<int> nodeIdx;
	int entityTag = 0;
	int entityDim = 0;
};

class Reader {
public:
	explicit Reader(const std::string& path) : in_(path) {
		if (!in_) {
			throw std::runtime_error(
				"readGmshMesh: cannot open '" + path + "'");
		}
	}

	bool getLine(std::string& s) {
		while (std::getline(in_, s)) {
			++lineNo_;
			if (!s.empty() && s.back() == '\r') s.pop_back();
			if (!s.empty()) return true;
		}
		return false;
	}

	[[noreturn]] void fail(const std::string& msg) const {
		throw std::runtime_error(
			"readGmshMesh: line " + std::to_string(lineNo_) + ": " + msg);
	}

	int line() const { return lineNo_; }

private:
	std::ifstream in_;
	int lineNo_ = 0;
};

void expectTag(Reader& r, const std::string& tag) {
	std::string s;
	if (!r.getLine(s) || s != tag) {
		r.fail("expected '" + tag + "', got '" + s + "'");
	}
}

void parseHeader(Reader& r) {
	expectTag(r, "$MeshFormat");
	std::string s;
	r.getLine(s);
	std::istringstream iss(s);
	double version = 0.0;
	int fileType = -1;
	int dataSize = 0;
	iss >> version >> fileType >> dataSize;
	if (version < 4.0 || version >= 5.0) {
		r.fail("only Gmsh format 4.x ASCII supported, got '" + s + "'");
	}
	if (fileType != 0) {
		r.fail("only ASCII Gmsh files supported (fileType=0), got '" + s + "'");
	}
	expectTag(r, "$EndMeshFormat");
}

std::vector<PhysicalName> parsePhysicalNamesBody(Reader& r) {
	std::vector<PhysicalName> result;
	std::string s;
	if (!r.getLine(s)) r.fail("unexpected EOF in $PhysicalNames");
	const int n = std::stoi(s);
	result.reserve(n);
	for (int i = 0; i < n; ++i) {
		if (!r.getLine(s)) r.fail("unexpected EOF in $PhysicalNames body");
		std::istringstream iss(s);
		PhysicalName p;
		iss >> p.dim >> p.tag;
		const std::size_t lo = s.find('"');
		const std::size_t hi = s.rfind('"');
		if (lo == std::string::npos || hi == lo) {
			r.fail("malformed physical name: '" + s + "'");
		}
		p.name = s.substr(lo + 1, hi - lo - 1);
		result.push_back(std::move(p));
	}
	expectTag(r, "$EndPhysicalNames");
	return result;
}

EntityPhysMap parseEntitiesBody(Reader& r) {
	EntityPhysMap result;
	std::string s;
	if (!r.getLine(s)) r.fail("unexpected EOF in $Entities");
	std::istringstream hdr(s);
	int nP = 0, nC = 0, nS = 0, nV = 0;
	hdr >> nP >> nC >> nS >> nV;

	auto readBlock = [&](int dim, int count, bool isPoint) {
		for (int i = 0; i < count; ++i) {
			if (!r.getLine(s)) r.fail("unexpected EOF in $Entities body");
			std::istringstream iss(s);
			int tag = 0;
			iss >> tag;
			// Skip the bounding box / coordinates: 3 numbers for points, 6 for
			// curves/surfaces/volumes.
			const int nSkip = isPoint ? 3 : 6;
			for (int k = 0; k < nSkip; ++k) {
				double dummy;
				iss >> dummy;
			}
			int nPhys = 0;
			iss >> nPhys;
			std::vector<int> phys(nPhys);
			for (int k = 0; k < nPhys; ++k) iss >> phys[k];
			// Bounding-entity tags (curves: bounding points; surfaces: bounding
			// curves; volumes: bounding surfaces) follow but are not needed.
			if (!phys.empty()) {
				result[{dim, tag}] = std::move(phys);
			}
		}
	};

	readBlock(0, nP, /*isPoint=*/true);
	readBlock(1, nC, /*isPoint=*/false);
	readBlock(2, nS, /*isPoint=*/false);
	readBlock(3, nV, /*isPoint=*/false);

	expectTag(r, "$EndEntities");
	return result;
}

void parseNodesBody(
	Reader& r,
	std::vector<double>& coords,
	std::unordered_map<int, int>& tagToIdx)
{
	std::string s;
	if (!r.getLine(s)) r.fail("unexpected EOF in $Nodes");
	std::istringstream hdr(s);
	int nBlocks = 0, nNodesTotal = 0, minTag = 0, maxTag = 0;
	hdr >> nBlocks >> nNodesTotal >> minTag >> maxTag;
	coords.reserve(coords.size() + 3 * nNodesTotal);
	tagToIdx.reserve(tagToIdx.size() + nNodesTotal);

	for (int b = 0; b < nBlocks; ++b) {
		if (!r.getLine(s)) r.fail("unexpected EOF in $Nodes block header");
		std::istringstream bh(s);
		int entDim = 0, entTag = 0, parametric = 0, nNodes = 0;
		bh >> entDim >> entTag >> parametric >> nNodes;
		if (parametric != 0) {
			r.fail("parametric coordinates in $Nodes are not supported");
		}
		std::vector<int> tags(nNodes);
		for (int i = 0; i < nNodes; ++i) {
			if (!r.getLine(s)) r.fail("unexpected EOF in $Nodes tags");
			tags[i] = std::stoi(s);
		}
		for (int i = 0; i < nNodes; ++i) {
			if (!r.getLine(s)) r.fail("unexpected EOF in $Nodes coords");
			std::istringstream cs(s);
			double x = 0, y = 0, z = 0;
			cs >> x >> y >> z;
			const int idx = static_cast<int>(coords.size() / 3);
			coords.push_back(x);
			coords.push_back(y);
			coords.push_back(z);
			tagToIdx[tags[i]] = idx;
		}
	}
	expectTag(r, "$EndNodes");
}

void parseElementsBody(
	Reader& r,
	const std::unordered_map<int, int>& tagToIdx,
	std::vector<VolumeElem>& volElems,
	std::vector<BoundaryElem>& bndElems,
	int& meshDim)
{
	std::string s;
	if (!r.getLine(s)) r.fail("unexpected EOF in $Elements");
	std::istringstream hdr(s);
	int nBlocks = 0, nElemsTotal = 0, minTag = 0, maxTag = 0;
	hdr >> nBlocks >> nElemsTotal >> minTag >> maxTag;

	std::vector<BoundaryElem> parsedElements;

	for (int b = 0; b < nBlocks; ++b) {
		if (!r.getLine(s)) r.fail("unexpected EOF in $Elements block header");
		std::istringstream bh(s);
		int entDim = 0, entTag = 0, gmshType = 0, nElems = 0;
		bh >> entDim >> entTag >> gmshType >> nElems;

		int nodesPerElem = 0;
		int elementDim = 0;
		switch (gmshType) {
		case kGmshLine2: nodesPerElem = 2; elementDim = 1; break;
		case kGmshTri3:  nodesPerElem = 3; elementDim = 2; break;
		case kGmshQuad4: nodesPerElem = 4; elementDim = 2; break;
		case kGmshTet4:  nodesPerElem = 4; elementDim = 3; break;
		case kGmshHex8:  nodesPerElem = 8; elementDim = 3; break;
		default:
			r.fail("unsupported Gmsh element type " + std::to_string(gmshType)
				+ " (supported: Line2, Tri3, Quad4, Tet4, Hex8)");
		}
		if (entDim != elementDim) {
			r.fail("Gmsh element type does not match entity dimension");
		}

		for (int i = 0; i < nElems; ++i) {
			if (!r.getLine(s)) r.fail("unexpected EOF in $Elements body");
			std::istringstream es(s);
			int elemTag = 0;
			es >> elemTag;
			std::vector<int> nodeIdx(nodesPerElem);
			for (int k = 0; k < nodesPerElem; ++k) {
				int gmshNodeTag = 0;
				es >> gmshNodeTag;
				auto it = tagToIdx.find(gmshNodeTag);
				if (it == tagToIdx.end()) {
					r.fail("element " + std::to_string(elemTag)
						+ " references unknown node tag "
						+ std::to_string(gmshNodeTag));
				}
				nodeIdx[k] = it->second;
			}
			parsedElements.push_back({std::move(nodeIdx), entTag, entDim});
			meshDim = std::max(meshDim, entDim);
		}
	}
	expectTag(r, "$EndElements");

	if (meshDim < 2) {
		r.fail("no Tri3, Quad4, Tet4 or Hex8 volume elements found in $Elements");
	}
	for (auto& elem : parsedElements) {
		if (elem.entityDim == meshDim) {
			volElems.push_back({std::move(elem.nodeIdx), elem.entityTag});
		} else {
			bndElems.push_back(std::move(elem));
		}
	}
}

// Build a sorted-tuple key from a node index list.
std::vector<int> canonical(std::vector<int> ids) {
	std::sort(ids.begin(), ids.end());
	return ids;
}

// Build (face-key -> {volElemId, localFaceId}) for fast boundary-element
// parent lookup. Each volume element contributes its local faces.
std::map<std::vector<int>, std::pair<int, int>> buildFaceMap(
	const std::vector<VolumeElem>& volElems, int meshDim)
{
	std::map<std::vector<int>, std::pair<int, int>> result;
	for (std::size_t e = 0; e < volElems.size(); ++e) {
		const auto& nodes = volElems[e].nodeIdx;
		const auto addFaces = [&](const auto& localFaces) {
			for (std::size_t f = 0; f < localFaces.size(); ++f) {
				std::vector<int> face;
				for (int localNode : localFaces[f]) {
					face.push_back(nodes[localNode]);
				}
				result[canonical(std::move(face))] =
					{static_cast<int>(e), static_cast<int>(f)};
			}
		};
		if (meshDim == 2 && nodes.size() == 3) {
			addFaces(Tri3::EDGE_NODES);
		} else if (meshDim == 2) {
			addFaces(Quad4::EDGE_NODES);
		} else if (nodes.size() == 4) {
			addFaces(Tet4::FACE_NODES);
		} else {
			addFaces(Hex8::FACE_NODES);
		}
	}
	return result;
}

// Parsed contents of an .msh file — the raw structures every overload of
// readGmshMesh needs after parsing. Shared by both single- and multi-
// material entry points.
struct ParsedMsh {
	std::vector<PhysicalName> physNames;
	EntityPhysMap entityPhys;
	std::vector<double> coords;
	std::unordered_map<int, int> tagToIdx;
	std::vector<VolumeElem> volElems;
	std::vector<BoundaryElem> bndElems;
	int meshDim = 0;
};

ParsedMsh parseGmshFile(const std::string& path) {
	Reader r(path);
	parseHeader(r);

	ParsedMsh out;
	std::string line;
	while (r.getLine(line)) {
		if (line == "$PhysicalNames") {
			out.physNames = parsePhysicalNamesBody(r);
		} else if (line == "$Entities") {
			out.entityPhys = parseEntitiesBody(r);
		} else if (line == "$Nodes") {
			parseNodesBody(r, out.coords, out.tagToIdx);
		} else if (line == "$Elements") {
			parseElementsBody(r, out.tagToIdx, out.volElems, out.bndElems,
				out.meshDim);
		} else if (!line.empty() && line[0] == '$' &&
				line.compare(0, 4, "$End") != 0) {
			// Unknown section — skip to its $End. Examples: $PartitionedEntities,
			// $Periodic, $GhostElements.
			const std::string endTag = "$End" + line.substr(1);
			std::string s;
			while (r.getLine(s) && s != endTag) {}
		}
	}

	if (out.meshDim != 2 && out.meshDim != 3) {
		throw std::runtime_error("readGmshMesh: failed to determine mesh dim");
	}
	return out;
}

// A name in $PhysicalNames may survive export with no meshed entity.
std::unordered_set<int> meshedVolumeGroupTags(const ParsedMsh& m) {
	std::unordered_set<int> entities;
	for (const auto& cell : m.volElems) entities.insert(cell.entityTag);
	std::unordered_set<int> tags;
	for (int entity : entities) {
		const auto it = m.entityPhys.find({m.meshDim, entity});
		if (it != m.entityPhys.end()) tags.insert(it->second.begin(), it->second.end());
	}
	return tags;
}

VectorXd buildX0(const std::vector<double>& coords, int meshDim) {
	const int nNodes = static_cast<int>(coords.size() / 3);
	VectorXd X0(meshDim * nNodes);
	for (int n = 0; n < nNodes; ++n) {
		for (int d = 0; d < meshDim; ++d) {
			X0(meshDim * n + d) = coords[3 * n + d];
		}
	}
	return X0;
}

std::vector<std::unique_ptr<Element>> buildVolumeElements(
	const std::vector<VolumeElem>& volElems,
	int meshDim,
	ProblemType problemType,
	bool useReducedIntegration,
	double hourglassStiffness)
{
	const Quadrature quad = (meshDim == 2)
		? (useReducedIntegration ? quadratureQuad1Pt() : quadratureQuad2x2())
		: (useReducedIntegration ? quadratureHex1Pt()  : quadratureHex2x2x2());
	const double kHg = useReducedIntegration ? hourglassStiffness : 0.0;

	std::vector<std::unique_ptr<Element>> elements;
	elements.reserve(volElems.size());
	for (const auto& v : volElems) {
		const bool isTri3 = meshDim == 2 && v.nodeIdx.size() == 3;
		const bool isTet4 = meshDim == 3 && v.nodeIdx.size() == 4;
		if (!useReducedIntegration && (isTri3 || isTet4)) {
			throw std::invalid_argument(
				std::string("readGmshMesh: ") + (isTri3 ? "Tri3" : "Tet4")
				+ " supports only one-point integration; set "
				"mesh.default_integration.rule to 'reduced'");
		}
		if (isTri3) {
			const std::array<int, 3> ids{v.nodeIdx[0], v.nodeIdx[1], v.nodeIdx[2]};
			elements.push_back(std::make_unique<Tri3>(ids, problemType));
		} else if (isTet4) {
			const std::array<int, 4> ids{
				v.nodeIdx[0], v.nodeIdx[1], v.nodeIdx[2], v.nodeIdx[3]};
			elements.push_back(std::make_unique<Tet4>(ids));
		} else if (meshDim == 2) {
			std::array<int, 4> ids{v.nodeIdx[0], v.nodeIdx[1],
			                       v.nodeIdx[2], v.nodeIdx[3]};
			elements.push_back(std::make_unique<Quad4>(
				ids, quad, problemType, kHg));
		} else {
			std::array<int, 8> ids{
				v.nodeIdx[0], v.nodeIdx[1], v.nodeIdx[2], v.nodeIdx[3],
				v.nodeIdx[4], v.nodeIdx[5], v.nodeIdx[6], v.nodeIdx[7]};
			elements.push_back(std::make_unique<Hex8>(ids, quad, kHg));
		}
	}
	return elements;
}

// Translate physical groups into named node sets and facet sets on the
// already-constructed Mesh. Identical for both readGmshMesh overloads —
// the difference is only in how material is bound before this is called.
void registerPhysicalGroups(
	Mesh& mesh,
	const ParsedMsh& m,
	const std::map<std::vector<int>, std::pair<int, int>>& faceMap)
{
	std::vector<int> tags(mesh.numNodes());
	for (const auto& [tag, index] : m.tagToIdx) tags[index] = tag;
	mesh.setNodeTags(std::move(tags));

	// (dim, physTag) -> ordered list of (entityDim, entityTag) carrying it.
	std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> physToEntities;
	for (const auto& kv : m.entityPhys) {
		for (int pt : kv.second) {
			physToEntities[{kv.first.first, pt}].push_back(kv.first);
		}
	}

	for (const auto& pn : m.physNames) {
		const auto key = std::make_pair(pn.dim, pn.tag);
		auto it = physToEntities.find(key);
		if (it == physToEntities.end()) continue;

		std::unordered_set<int> nodeSet;
		std::vector<Facet> facetSet;

		for (const auto& [eDim, eTag] : it->second) {
			if (pn.dim == m.meshDim) {
				// Volume group — collect nodes from every volume element that
				// sits on this entity.
				for (std::size_t e = 0; e < m.volElems.size(); ++e) {
					if (m.volElems[e].entityTag != eTag) continue;
					for (int n : m.volElems[e].nodeIdx) nodeSet.insert(n);
				}
			} else if (pn.dim == m.meshDim - 1) {
				// Boundary group — collect nodes and look up parent faces.
				for (const auto& be : m.bndElems) {
					if (be.entityDim != eDim || be.entityTag != eTag) continue;
					for (int n : be.nodeIdx) nodeSet.insert(n);
					auto fit = faceMap.find(canonical(be.nodeIdx));
					if (fit == faceMap.end()) {
						throw std::runtime_error(
							"readGmshMesh: boundary element on physical group '"
							+ pn.name + "' is not adjacent to any volume element");
					}
					facetSet.push_back({fit->second.first, fit->second.second});
				}
			} else if (pn.dim == 0) {
				// Point group — see comment in the legacy implementation for
				// the rationale; currently silently skipped.
			}
			// Other dims (e.g. 1D physical groups in a 3D mesh) are dropped:
			// they describe edges, not faces, so there is no facet to build.
		}

		if (!nodeSet.empty()) {
			std::vector<int> nodes(nodeSet.begin(), nodeSet.end());
			std::sort(nodes.begin(), nodes.end());
			mesh.addNodeSet(pn.name, std::move(nodes));
		}
		if (!facetSet.empty()) {
			mesh.addFacetSet(pn.name, std::move(facetSet));
		}
	}
}

// Build a per-element material index by mapping each volume element's
// gmsh entityTag to the volume-dimensional PhysicalGroup it sits on, and
// then to the matching entry in `materialsByName`. Also performs full
// coverage validation:
//   * every meshed volume PhysicalGroup must find a matching JSON material;
//   * every JSON material must match some volume PhysicalGroup;
//   * every volume element must belong to some volume PhysicalGroup.
// All violations throw std::runtime_error with the offending name(s).
//
// Output:
//   materials                 — registry, in iteration order of materialsByName.
//   materialIndexPerElement  — parallel to m.volElems.
struct MaterialBinding {
	std::vector<std::shared_ptr<MaterialModel>> materials;
	std::vector<int> materialIndexPerElement;
	std::vector<std::string> regionNames;
};

MaterialBinding bindMaterialsByGroupName(
	const ParsedMsh& m,
	const std::map<std::string, std::shared_ptr<MaterialModel>>& materialsByName)
{
	// (dim, physTag) -> entities carrying it (only volume-dim used here).
	std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> physToEntities;
	for (const auto& kv : m.entityPhys) {
		for (int pt : kv.second) {
			physToEntities[{kv.first.first, pt}].push_back(kv.first);
		}
	}

	// volume entityTag -> PhysicalGroup name (built only from groups at
	// pn.dim == m.meshDim — boundary groups are irrelevant for binding).
	std::map<int, std::string> volEntityToGroupName;
	const auto meshedTags = meshedVolumeGroupTags(m);
	std::map<std::string, bool> volGroupNames;
	for (const auto& pn : m.physNames) {
		if (pn.dim != m.meshDim) continue;
		volGroupNames[pn.name] |= meshedTags.contains(pn.tag);
		auto it = physToEntities.find({pn.dim, pn.tag});
		if (it == physToEntities.end()) continue;
		for (const auto& [eDim, eTag] : it->second) {
			volEntityToGroupName[eTag] = pn.name;
		}
	}

	// Build registry in materialsByName's iteration order (std::map → sorted
	// by name); record name → index. Both checks below run against this map.
	std::map<std::string, int> nameToMatIdx;
	std::vector<std::shared_ptr<MaterialModel>> materials;
	materials.reserve(materialsByName.size());
	std::vector<std::string> regionNames;
	for (const auto& [name, mat] : materialsByName) {
		if (!mat) {
			throw std::invalid_argument(
				"readGmshMesh: null material for group '" + name + "'");
		}
		nameToMatIdx[name] = static_cast<int>(materials.size());
		materials.push_back(mat);
		regionNames.push_back(name);
	}

	// Coverage check (1): every meshed volume PhysicalGroup needs a JSON entry.
	for (const auto& [name, meshed] : volGroupNames) {
		if (meshed && !nameToMatIdx.count(name)) {
			throw std::runtime_error(
				"readGmshMesh: Gmsh PhysicalGroup '" + name
				+ "' at volume dimension has no matching entry in JSON \"materials\"");
		}
	}
	// Coverage check (2): every JSON entry must match some volume group.
	for (const auto& [name, _] : nameToMatIdx) {
		if (!volGroupNames.count(name)) {
			throw std::runtime_error(
				"readGmshMesh: JSON material '" + name
				+ "' has no matching Gmsh PhysicalGroup at volume dimension");
		}
	}

	// Per-element binding.
	std::vector<int> materialIndexPerElement(m.volElems.size(), -1);
	for (std::size_t e = 0; e < m.volElems.size(); ++e) {
		auto itEnt = volEntityToGroupName.find(m.volElems[e].entityTag);
		if (itEnt == volEntityToGroupName.end()) {
			throw std::runtime_error(
				"readGmshMesh: volume element index " + std::to_string(e)
				+ " (entityTag=" + std::to_string(m.volElems[e].entityTag)
				+ ") does not belong to any volume PhysicalGroup — cannot "
				"assign a material");
		}
		materialIndexPerElement[e] = nameToMatIdx.at(itEnt->second);
	}

	return {std::move(materials), std::move(materialIndexPerElement), std::move(regionNames)};
}

} // namespace

std::vector<std::string> readGmshVolumeGroupNames(
	const std::string& path, ProblemType problemType, std::set<std::string>* emptyGroups)
{
	const ParsedMsh m = parseGmshFile(path);
	const int dim = problemType == ProblemType::ThreeDimensional ? 3 : 2;
	if (m.meshDim != dim) {
		throw std::invalid_argument("readGmshVolumeGroupNames: problem dimension does not match mesh");
	}
	std::vector<std::string> names;
	std::set<std::string> active;
	const auto meshedTags = meshedVolumeGroupTags(m);
	for (const auto& group : m.physNames) {
		if (group.dim != dim) continue;
		names.push_back(group.name);
		if (meshedTags.contains(group.tag)) active.insert(group.name);
	}
	std::sort(names.begin(), names.end());
	names.erase(std::unique(names.begin(), names.end()), names.end());
	if (emptyGroups) {
		emptyGroups->clear();
		for (const auto& name : names)
			if (!active.contains(name)) emptyGroups->insert(name);
	}
	return names;
}

Mesh readGmshMesh(
	const std::string& path,
	ProblemType problemType,
	std::shared_ptr<MaterialModel> material,
	std::optional<double> density,
	double hourglassStiffness,
	bool useReducedIntegration)
{
	if (!useReducedIntegration && hourglassStiffness != 0.0) {
		throw std::invalid_argument(
			"readGmshMesh: hourglassStiffness must be 0 with full integration");
	}

	ParsedMsh m = parseGmshFile(path);
	VectorXd X0 = buildX0(m.coords, m.meshDim);
	auto elements = buildVolumeElements(m.volElems, m.meshDim, problemType,
		useReducedIntegration, hourglassStiffness);

	Mesh mesh(m.meshDim, std::move(X0), std::move(elements),
		std::move(material), density);

	registerPhysicalGroups(mesh, m, buildFaceMap(m.volElems, m.meshDim));
	return mesh;
}

Mesh readGmshMesh(
	const std::string& path,
	ProblemType problemType,
	const std::map<std::string, std::shared_ptr<MaterialModel>>& materialsByName,
	std::optional<double> density,
	double hourglassStiffness,
	bool useReducedIntegration)
{
	if (materialsByName.empty()) {
		throw std::invalid_argument(
			"readGmshMesh: materialsByName must be non-empty");
	}
	if (!useReducedIntegration && hourglassStiffness != 0.0) {
		throw std::invalid_argument(
			"readGmshMesh: hourglassStiffness must be 0 with full integration");
	}

	ParsedMsh m = parseGmshFile(path);
	VectorXd X0 = buildX0(m.coords, m.meshDim);
	auto elements = buildVolumeElements(m.volElems, m.meshDim, problemType,
		useReducedIntegration, hourglassStiffness);

	MaterialBinding binding = bindMaterialsByGroupName(m, materialsByName);

	Mesh mesh(m.meshDim, std::move(X0), std::move(elements),
		std::move(binding.materials),
		std::move(binding.materialIndexPerElement),
		density, std::move(binding.regionNames));

	registerPhysicalGroups(mesh, m, buildFaceMap(m.volElems, m.meshDim));
	return mesh;
}
