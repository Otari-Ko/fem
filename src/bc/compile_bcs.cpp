#include "bc/compile_bcs.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>

#include "element/element.h"
#include "quadrature/quadrature_rules.h"

namespace {

void compilePeriodic(const PeriodicBc& periodic, const BoundarySpec& spec,
	const Mesh& mesh, BoundaryConditions& bcs)
{
	const Eigen::Map<const Eigen::Matrix<double, 2, Eigen::Dynamic>> x(
		mesh.X0().data(), 2, mesh.numNodes());
	if (x.cols() == 0 || !x.allFinite() || !periodic.H.allFinite()) {
		throw std::invalid_argument("Periodic BC requires finite coordinates and H");
	}
	const Vector2d min = x.rowwise().minCoeff();
	const Vector2d max = x.rowwise().maxCoeff();
	const Vector2d width = max - min;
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

	// Outer sides must be covered by actual mesh boundary edges.
	std::map<std::pair<int, int>, int> edgeCounts;
	for (const auto& element : mesh.elements()) {
		const auto& nodes = element->nodeIds();
		for (std::size_t i = 0; i < nodes.size(); ++i) {
			++edgeCounts[std::minmax(nodes[i], nodes[(i + 1) % nodes.size()])];
		}
	}
	for (int axis = 0; axis < 2; ++axis) {
		const int tangent = 1 - axis;
		const std::string side = axis == 0 ? "x" : "y";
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
		for (std::size_t i = 0; i < minus.size(); ++i) {
			const double target = x(tangent, minus[i]);
			const double match = x(tangent, plus[i]);
			if (std::abs(match - target) > tol
				|| (i > 0 && (std::abs(x(tangent, plus[i - 1]) - target) <= tol
					|| std::abs(x(tangent, minus[i - 1]) - match) <= tol))
				|| (i + 1 < minus.size() && (std::abs(x(tangent, plus[i + 1]) - target) <= tol
					|| std::abs(x(tangent, minus[i + 1]) - match) <= tol))
				|| std::abs(x(axis, plus[i]) - x(axis, minus[i]) - width[axis]) > tol) {
				throw std::invalid_argument("Periodic BC has no unique translated match on "
					+ side + " for node " + std::to_string(minus[i]));
			}
			parent[root(plus[i])] = root(minus[i]);
			linked[minus[i]] = true;
			linked[plus[i]] = true;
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
		for (int node : nodes) {
			if (node != group.referenceNode) {
				Vector3d offset = Vector3d::Zero();
				offset.head<2>() = x.col(node) - x.col(group.referenceNode);
				group.dependentNodes.push_back(node);
				group.referenceOffsets.push_back(offset);
			}
		}
		bcs.periodicClasses.push_back(std::move(group));
	}
	const auto checkDirichlet = [&](int dof) {
		if (linked[dof / 2]) {
			throw std::invalid_argument("Periodic BC conflicts with Dirichlet at node "
				+ std::to_string(dof / 2));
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
	bcs.FMacro = [amplitude, h = periodic.H](double t) {
		Matrix3d FMacro = Matrix3d::Identity();
		FMacro.topLeftCorner<2, 2>() += amplitude->evaluate(t) * h;
		return FMacro;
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

			const double base = d.baseValue[comp];
			const bool isStaticZero = (base == 0.0) && (amp == nullptr);

			for (int nodeId : nodes) {
				const int dof = dim * nodeId + comp;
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
		if (dim != 2 || problemType != ProblemType::PlaneStrain) {
			throw std::invalid_argument("Periodic BC is supported only in plane strain");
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
