#include "bc/compile_bcs.h"

#include <stdexcept>
#include <utility>

#include "element/element.h"
#include "quadrature/quadrature_rules.h"

BoundaryConditions compileBoundarySpec(const BoundarySpec& spec, const Mesh& mesh)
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
