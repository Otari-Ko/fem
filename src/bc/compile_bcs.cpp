#include "bc/compile_bcs.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>

#include "element/element.h"
#include "element/hex8.h"
#include "element/tet4.h"
#include "quadrature/quadrature_rules.h"

namespace {

using ReferenceCoordinates = Eigen::Map<const MatrixXd>;
using FacePartition = std::set<std::vector<int>>;

std::array<FacePartition, 6> collectOuterFaces(const Mesh& mesh,
	const ReferenceCoordinates& x, const VectorXd& min, const VectorXd& max, double tol)
{
	std::array<FacePartition, 6> partitions;
	for (const auto& element : mesh.elements()) {
		const auto& nodes = element->nodeIds();
		const auto addFaces = [&](const auto& faceTable) {
			for (const auto& face : faceTable) {
				for (int axis = 0; axis < 3; ++axis) {
					for (int side = 0; side < 2; ++side) {
						const double plane = side == 0 ? min[axis] : max[axis];
						if (!std::all_of(face.begin(), face.end(), [&](int localNode) {
							return std::abs(x(axis, nodes[localNode]) - plane) <= tol;
						})) {
							continue;
						}
						std::vector<int> faceNodes;
						for (int localNode : face) {
							faceNodes.push_back(nodes[localNode]);
						}
						std::sort(faceNodes.begin(), faceNodes.end());
						const auto inserted = partitions[2 * axis + side].insert(std::move(faceNodes));
						if (!inserted.second) {
							throw std::invalid_argument("Periodic BC found a repeated face on an outer plane");
						}
					}
				}
			}
		};
		if (element->numNodes() == 4) {
			addFaces(Tet4::FACE_NODES);
		} else if (element->numNodes() == 8) {
			addFaces(Hex8::FACE_NODES);
		} else {
			throw std::invalid_argument("Periodic BC in 3D requires Tet4 or Hex8 elements");
		}
	}
	return partitions;
}

void checkFacePartitions(const FacePartition& minus, const FacePartition& plus,
	const std::vector<int>& matches, std::size_t nodeCount, const std::string& axis)
{
	std::set<int> coveredNodes;
	if (minus.empty() || minus.size() != plus.size()) {
		throw std::invalid_argument("Periodic BC requires matching face partitions along " + axis);
	}
	for (const auto& nodes : minus) {
		std::vector<int> translated;
		for (int node : nodes) {
			translated.push_back(matches[node]);
			coveredNodes.insert(node);
		}
		std::sort(translated.begin(), translated.end());
		if (!plus.contains(translated)) {
			throw std::invalid_argument("Periodic BC found different face connectivity along " + axis);
		}
	}
	if (coveredNodes.size() != nodeCount) {
		throw std::invalid_argument("Periodic BC found nodes without a boundary face along " + axis);
	}
}

void compilePeriodic(const PeriodicBc& periodic, const BoundarySpec& spec,
	const Mesh& mesh, BoundaryConditions& bcs)
{
	const int dim = mesh.dim();
	const ReferenceCoordinates x(mesh.X0().data(), dim, mesh.numNodes());
	if (periodic.H.rows() != dim || periodic.H.cols() != dim) {
		throw std::invalid_argument("Periodic BC requires H to match the mesh dimension");
	}
	if (x.cols() == 0 || !x.allFinite() || !periodic.H.allFinite()) {
		throw std::invalid_argument("Periodic BC requires finite coordinates and H");
	}
	const VectorXd min = x.rowwise().minCoeff();
	const VectorXd max = x.rowwise().maxCoeff();
	const VectorXd width = max - min;
	const double tol = periodic.tolerance.value_or(1e-8 * width.maxCoeff());
	if (!width.allFinite() || !std::isfinite(tol) || tol <= 0.0
		|| tol >= 0.5 * width.minCoeff()) {
		throw std::invalid_argument("Periodic BC requires positive cell widths and a tolerance smaller than half either width");
	}

	std::vector<int> parent(mesh.numNodes());
	std::vector<bool> linked(mesh.numNodes(), false);
	std::iota(parent.begin(), parent.end(), 0);
	const auto root = [&parent](int node) {
		while (parent[node] != node) {
			parent[node] = parent[parent[node]];
			node = parent[node];
		}
		return node;
	};
	int anchor = -1;
	for (int node = 0; node < x.cols(); ++node) {
		if ((x.col(node) - min).cwiseAbs().maxCoeff() <= tol) {
			if (anchor >= 0) {
				throw std::invalid_argument("Periodic BC found multiple lower-left corner nodes");
			}
			anchor = node;
		}
	}
	if (anchor < 0) {
		throw std::invalid_argument("Periodic BC requires a lower-left corner node");
	}

	// Outer sides must be covered by a corresponding partition of mesh facets.
	std::map<std::pair<int, int>, int> edgeCounts;
	std::array<FacePartition, 6> facePartitions;
	if (dim == 2) {
		for (const auto& element : mesh.elements()) {
			const auto& nodes = element->nodeIds();
			for (std::size_t i = 0; i < nodes.size(); ++i) {
				++edgeCounts[std::minmax(nodes[i], nodes[(i + 1) % nodes.size()])];
			}
		}
	} else {
		facePartitions = collectOuterFaces(mesh, x, min, max, tol);
	}
	for (int axis = 0; axis < dim; ++axis) {
		const int tangent = (axis + 1) % dim;
		const std::string side(1, "xyz"[axis]);
		std::vector<int> sides[2];
		for (int face = 0; face < 2; ++face) {
			const double plane = face == 0 ? min[axis] : max[axis];
			auto& nodes = sides[face];
			for (int node = 0; node < x.cols(); ++node) {
				if (std::abs(x(axis, node) - plane) <= tol) {
					nodes.push_back(node);
				}
			}
			std::sort(nodes.begin(), nodes.end(), [&](int a, int b) {
				return x(tangent, a) < x(tangent, b);
			});
			if (dim == 3) {
				continue;
			}
			if (nodes.size() < 2 || x(tangent, nodes.front()) - min[tangent] > tol
				|| max[tangent] - x(tangent, nodes.back()) > tol) {
				throw std::invalid_argument("Periodic BC requires a complete rectangular side along " + side);
			}
			for (std::size_t i = 1; i < nodes.size(); ++i) {
				const auto edge = edgeCounts.find(std::minmax(nodes[i - 1], nodes[i]));
				if (edge == edgeCounts.end() || edge->second != 1) {
					throw std::invalid_argument("Periodic BC found a gap or invalid boundary edge on " + side);
				}
			}
		}
		const auto& minus = sides[0];
		const auto& plus = sides[1];
		if (minus.size() != plus.size()) {
			throw std::invalid_argument("Periodic BC found different node counts on opposite " + side + " sides");
		}
		std::vector<int> matches(mesh.numNodes(), -1);
		std::vector<bool> matched(mesh.numNodes(), false);
		for (int node : minus) {
			const double target = x(tangent, node);
			const auto first = std::lower_bound(plus.begin(), plus.end(), target - tol,
				[&](int candidate, double lower) { return x(tangent, candidate) < lower; });
			int match = -1;
			for (auto it = first; it != plus.end() && x(tangent, *it) <= target + tol; ++it) {
				Vector3d mismatch = Vector3d::Zero();
				mismatch.head(dim) = x.col(*it) - x.col(node);
				mismatch[axis] -= width[axis];
				if (mismatch.cwiseAbs().maxCoeff() <= tol) {
					if (match >= 0) {
						throw std::invalid_argument("Periodic BC has ambiguous translated matches on "
							+ side + " for node " + std::to_string(node));
					}
					match = *it;
				}
			}
			if (match < 0 || matched[match]) {
				throw std::invalid_argument("Periodic BC has no unique translated match on "
					+ side + " for node " + std::to_string(node));
			}
			matches[node] = match;
			matched[match] = true;
			parent[root(match)] = root(node);
			linked[node] = true;
			linked[match] = true;
		}
		if (dim == 3) {
			checkFacePartitions(facePartitions[2 * axis], facePartitions[2 * axis + 1],
				matches, minus.size(), side);
		}
	}

	std::map<int, std::vector<int>> groups;
	for (int node = 0; node < x.cols(); ++node) {
		if (linked[node]) {
			groups[root(node)].push_back(node);
		}
	}
	for (auto& [representative, nodes] : groups) {
		BoundaryConditions::PeriodicClass group;
		group.anchored = representative == root(anchor);
		group.referenceNode = group.anchored ? anchor : nodes.front();
		int classAxes = -1;
		std::set<int> classSides;
		for (int node : nodes) {
			int axes = 0;
			int upper = 0;
			for (int axis = 0; axis < dim; ++axis) {
				if (std::abs(x(axis, node) - max[axis]) <= tol) {
					upper |= 1 << axis;
				}
				if ((upper & (1 << axis)) || std::abs(x(axis, node) - min[axis]) <= tol) {
					axes |= 1 << axis;
				}
			}
			if ((classAxes >= 0 && axes != classAxes) || !classSides.insert(upper).second) {
				throw std::invalid_argument("Periodic BC found inconsistent edge or corner links at node "
					+ std::to_string(node));
			}
			classAxes = axes;
			if (node != group.referenceNode) {
				Vector3d offset = Vector3d::Zero();
				offset.head(dim) = x.col(node) - x.col(group.referenceNode);
				group.dependentNodes.push_back(node);
				group.referenceOffsets.push_back(offset);
			}
		}
		if (nodes.size() != (std::size_t{1} << std::popcount(static_cast<unsigned>(classAxes)))
			|| (group.anchored && nodes.size() != (std::size_t{1} << dim))) {
			throw std::invalid_argument("Periodic BC found an incomplete class at node "
				+ std::to_string(group.referenceNode));
		}
		bcs.periodicClasses.push_back(std::move(group));
	}
	const auto checkDirichlet = [&](int dof) {
		if (linked[dof / dim]) {
			throw std::invalid_argument("Periodic BC conflicts with Dirichlet at node "
				+ std::to_string(dof / dim));
		}
	};
	for (int dof : bcs.fixedDofs) {
		checkDirichlet(dof);
	}
	for (const auto& prescribed : bcs.prescribedDisp) {
		checkDirichlet(prescribed.dof);
	}
	const AmplitudeCurve* amplitude = spec.findAmplitude(periodic.amplitudeName);
	if (amplitude == nullptr) {
		throw std::invalid_argument("Periodic BC requires a named amplitude");
	}
	Matrix3d h = Matrix3d::Zero();
	h.topLeftCorner(dim, dim) = periodic.H;
	bcs.FMacro = [amplitude, h](double t) -> Matrix3d {
		return Matrix3d::Identity() + amplitude->evaluate(t) * h;
	};
}

} // namespace

BoundaryConditions compileBoundarySpec(const BoundarySpec& spec, const Mesh& mesh,
	std::optional<ProblemType> problemType)
{
	if (!spec.nodalForce.empty()) {
		throw std::runtime_error(
			"compileBoundarySpec: NodalForceBc not implemented in the explicit "
			"solver yet (use PressureBc for surface tractions; concentrated "
			"nodal forces are deferred until they are actually needed)");
	}

	BoundaryConditions bcs;
	const int dim = mesh.dim();

	for (const auto& d : spec.dirichlet) {
		const std::vector<int>& nodes = mesh.nodeSet(d.groupName);
		const AmplitudeCurve* amp = spec.findAmplitude(d.amplitudeName);
		const auto& scale = d.coordinateScale;
		if (scale && (scale->axis < 0 || scale->axis >= dim)) {
			throw std::runtime_error(
				"compileBoundarySpec: coordinate_scale axis on group '" + d.groupName
				+ "' is outside the mesh dimension");
		}

		for (int comp = 0; comp < 3; ++comp) {
			if (!d.fixed[comp]) {
				continue;
			}
			if (comp >= dim) {
				throw std::runtime_error(
					"compileBoundarySpec: DirichletBc on group '" + d.groupName
					+ "' fixes component " + std::to_string(comp)
					+ " but mesh dim is " + std::to_string(dim));
			}

			for (int nodeId : nodes) {
				const int dof = dim * nodeId + comp;
				double base = d.baseValue[comp];
				if (scale) {
					base *= (mesh.X0()(dim * nodeId + scale->axis) - scale->origin) / scale->length;
				}
				const bool isStaticZero = (base == 0.0) && (amp == nullptr || scale.has_value());
				if (isStaticZero) {
					bcs.fixedDofs.push_back(dof);
				} else {
					BoundaryConditions::PrescribedDisp pd;
					pd.dof = dof;
					if (amp != nullptr) {
						pd.displacement = [base, amp](double t) {
							return base * amp->evaluate(t);
						};
					} else {
						pd.displacement = [base](double /*t*/) {
							return base;
						};
					}
					bcs.prescribedDisp.push_back(std::move(pd));
				}
			}
		}
	}

	if (spec.periodic) {
		if ((dim != 2 || problemType != ProblemType::PlaneStrain)
			&& (dim != 3 || problemType != ProblemType::ThreeDimensional)) {
			throw std::invalid_argument("Periodic BC is supported in plane strain and 3D");
		}
		compilePeriodic(*spec.periodic, spec, mesh, bcs);
	}

	// Use a single integration point on each parent surface domain.
	const Quadrature surfaceQuad = (dim == 2)
		? quadratureLine1Pt()
		: quadratureQuad1Pt();
	const Quadrature surfaceTri = quadratureTri1Pt();

	const auto& elements = mesh.elements();
	for (const auto& p : spec.pressure) {
		if (!mesh.hasFacetSet(p.groupName)) {
			throw std::runtime_error(
				"compileBoundarySpec: PressureBc references unknown facet set '"
				+ p.groupName + "' (must be a Mesh facet set, typically a "
				"gmsh boundary physical group)");
		}
		const std::vector<Facet>& facets = mesh.facetSet(p.groupName);
		const AmplitudeCurve* amp = spec.findAmplitude(p.amplitudeName);
		const double base = p.baseValue;

		for (const Facet& f : facets) {
			if (f.elemId < 0
				|| static_cast<std::size_t>(f.elemId) >= elements.size()) {
				throw std::runtime_error(
					"compileBoundarySpec: PressureBc on '" + p.groupName
					+ "' references invalid element id "
					+ std::to_string(f.elemId));
			}
			const Element& parent = *elements[f.elemId];

			PressureLoad load;
			load.surface = parent.makeSurfaceElement(
				f.localFaceId,
				dim == 3 && parent.numNodes() == 4 ? surfaceTri : surfaceQuad);
			if (amp != nullptr) {
				load.pressureAtTime = [base, amp](double t) {
					return base * amp->evaluate(t);
				};
			} else {
				load.pressureAtTime = [base](double /*t*/) {
					return base;
				};
			}
			bcs.pressureLoads.push_back(std::move(load));
		}
	}

	return bcs;
}
