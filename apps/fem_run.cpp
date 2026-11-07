// fem_run — single-file driver for the FEM solver.
//
// Usage:  fem_run <config.json>
//
// All JSON parsing is done up-front by loadRunConfig() in src/io/json/.
// This file is meant to read like a guided tour of the solver pipeline:
// every numbered step in main() is one tangible action (open mesh, build
// solver, run, ...) with a one-line echo so the runtime log mirrors the
// source file.
//
// Schema (with examples) — single source of truth — is documented at the
// top of src/io/json/config.h. Every path in the JSON is resolved relative
// to the JSON file's directory.
//
// Material-binding policy:
//
// Material types: "neo_hookean", "mct", "crystal_plasticity".
// Crystal plasticity requires nine numeric params:
// {"c11":107300,"c12":60900,"c44":28300,"eta":5,"p":2,
//  "h0":534,"tau0":60,"taus":108,"q":1.4}.
// Optional boolean "preserve_plastic_volume" normalizes Fp (default false).
// Optional boolean "use_elastic_slip_geometry" resolves slip from Fe (default false).
// Stresses are in MPa for the mm-tonne-second examples, eta in seconds;
// c11 > c12, c44 > 0, eta > 0, p > 0, h0 >= 0, taus > tau0 > 0.
// See examples/crystal_plasticity_single/shear.json for a complete run.
//
//   With no "groups": one material binds to all elements; multiple entries
//   match volume PhysicalGroup names by key. If any entry has "groups",
//   all entries use strict coverage: exact names or trailing-star prefixes,
//   every rule matches, and every volume group belongs to one entry.
//   An entry without groups then uses its key. One legacy entry with an
//   orientation CSV binds its rows to all volume groups by name.
//
//   Euler orientations: {"type":"euler_bunge","angles":[phi1,Phi,phi2]}
//   or {"type":"euler_bunge","file":"grains.csv"}, radians, paths relative
//   to the JSON. CSV header: group,phi1,Phi,phi2; exact coverage required.
//
//   A material entry may carry an optional "orientation" object to model
//   curvilinear anisotropy (the material's stiffness axes follow a frame
//   that varies with position). Currently the analytical cylindrical field
//   remains available:
//
//     "materials": {
//       "wall": {
//         "type": "mct",
//         "params": { ... },
//         "orientation": {
//           "type":   "cylindrical",
//           "axis":   "Z",              // "X"|"Y"|"Z" or [ax, ay, az]
//           "origin": [0.0, 0.0, 0.0]   // optional; a point on the axis
//         }
//       }
//     }
//
//   Local axes map as 1=radial, 2=axial, 3=circumferential. Orientation is
//   evaluated once per Gauss point from the reference configuration. It is
//   supported per region with either one or several material entries.

#include <algorithm>
#include <chrono>
#include <exception>
#include <format>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "bc/boundary_spec.h"
#include "bc/compile_bcs.h"
#include "io/bc_json.h"
#include "io/gmsh_reader.h"
#include "io/json/config.h"
#include "io/output_field.h"
#include "io/output_fields_standard.h"
#include "io/time_probe.h"
#include "io/time_series_recorder.h"
#include "io/vtk_snapshot_observer.h"
#include "io/vtk_writer.h"
#include "mesh/mesh.h"
#include "solver/explicit_cd.h"

namespace {

// Expand exact/prefix group rules into one material entry per volume group.
// A sole legacy entry with CSV binds to all volume groups by their names.
std::map<std::string, const MaterialEntry*> resolveMaterialGroups(
	const std::vector<MaterialEntry>& materials,
	const std::vector<std::string>& groups, bool soleCsv)
{
	std::map<std::string, const MaterialEntry*> owners;
	std::vector<std::string> errors;
	for (const auto& material : materials) {
		std::set<std::string> selected;
		if (soleCsv) {
			selected.insert(groups.begin(), groups.end());
		} else {
			const auto patterns = material.groups.value_or(std::vector<std::string>{material.name});
			for (const auto& pattern : patterns) {
				bool matched = false;
				for (const auto& group : groups) {
					const bool match = material.groups.has_value() && pattern.ends_with('*')
						? group.starts_with(pattern.substr(0, pattern.size()-1)) : group == pattern;
					if (match) { selected.insert(group); matched = true; }
				}
				if (!matched) errors.push_back("unmatched pattern '" + pattern + "' of '" + material.name + "'");
			}
		}
		for (const auto& group : selected) {
			if (!owners.emplace(group, &material).second)
				errors.push_back("group '" + group + "' assigned to multiple materials");
		}
	}
	for (const auto& group : groups)
		if (!owners.contains(group)) errors.push_back("unbound group '" + group + "'");
	if (groups.empty()) errors.push_back("mesh has no volume PhysicalGroups");
	for (const auto& material : materials) {
		if (material.grainOrientations.empty()) continue;
		for (const auto& [group, entry] : owners)
			if (entry == &material && !material.grainOrientations.contains(group))
				errors.push_back("missing orientation for group '" + group + "'");
		for (const auto& [group, Q] : material.grainOrientations) {
			(void)Q;
			if (!owners.contains(group) || owners.at(group) != &material)
				errors.push_back("orphan orientation group '" + group + "' for '" + material.name + "'");
		}
	}
	if (!errors.empty()) {
		std::string message = "material group binding:";
		for (const auto& error : errors) message += " " + error + ";";
		throw std::invalid_argument(message);
	}
	return owners;
}

// Pretty-print the field list for the startup echo line.
std::string fieldListString(
	const std::vector<std::unique_ptr<OutputField>>& fs)
{
	if (fs.empty()) return "[]";
	std::string s = "[";
	for (size_t i = 0; i < fs.size(); ++i) {
		if (i) s += ", ";
		s += fs[i]->name();
	}
	return s + "]";
}

} // namespace

// =============================================================================
// main — every meaningful step is a numbered block with its own echo line.
// =============================================================================
int main(int argc, char** argv)
{
	try {
		// ---------------------------------------------------------------------
		// Step 1. Parse argv: one positional arg, the JSON config path.
		// ---------------------------------------------------------------------
		if (argc != 2) {
			std::cerr << std::format("usage: {} <config.json>\n",
				argc > 0 ? argv[0] : "fem_run");
			return 2;
		}

		// ---------------------------------------------------------------------
		// Step 2. Parse the entire JSON config in one call. All schema
		// validation, path resolution, and material construction happen
		// inside loadRunConfig — no JSON details leak out into this file.
		// ---------------------------------------------------------------------
		RunConfig cfg = loadRunConfig(argv[1]);

		std::cout << std::format(
			"[fem_run] config:    {}\n", cfg.configPath.string());

		// ---------------------------------------------------------------------
		// Step 3. Resolve the material-binding policy (see header comment).
		//
		// Explicit groups or CSV require named-region binding. Otherwise
		// retain the legacy cardinality rule described in the header.
		// ---------------------------------------------------------------------
		if (cfg.materials.empty()) {
			throw std::runtime_error(
				"\"materials\" must contain at least one entry");
		}

		// ---------------------------------------------------------------------
		// Step 4. Read the Gmsh mesh and bind the materials.
		// Element type (Quad4 / Hex8) is auto-detected by readGmshMesh from
		// the .msh element types. Mesh's constructor calls Element::setMaterial
		// per element (one in the single-material path, per-region in the
		// multi-material path), then fills the per-Gauss-point reference cache.
		// ---------------------------------------------------------------------
		const bool explicitGroups = std::any_of(cfg.materials.begin(), cfg.materials.end(),
			[](const MaterialEntry& m) { return m.groups.has_value(); });
		const bool soleCsv = cfg.materials.size() == 1 && !explicitGroups
			&& !cfg.materials.front().grainOrientations.empty();
		const bool anyCsv = std::any_of(cfg.materials.begin(), cfg.materials.end(),
			[](const MaterialEntry& m) { return !m.grainOrientations.empty(); });
		std::map<std::string, const MaterialEntry*> regions;
		if (explicitGroups || anyCsv) {
			regions = resolveMaterialGroups(cfg.materials,
				readGmshVolumeGroupNames(cfg.mesh.path.string(), cfg.mesh.problemType), soleCsv);
		} else if (cfg.materials.size() > 1) {
			for (const auto& entry : cfg.materials) regions.emplace(entry.name, &entry);
		}
		Mesh mesh = [&] {
			if (regions.empty()) {
				const MaterialEntry& mat = cfg.materials.front();
				std::cout << std::format("[fem_run] material: \"{}\" (type={}) bound to all elements\n",
					mat.name, mat.typeName);
				return readGmshMesh(cfg.mesh.path.string(), cfg.mesh.problemType,
					mat.model, cfg.mesh.density, cfg.mesh.hourglassStiffness, cfg.mesh.reducedIntegration);
			}
			std::map<std::string, std::shared_ptr<MaterialModel>> materialsByName;
			for (const auto& [group, entry] : regions) materialsByName.emplace(group, entry->model);
			std::cout << std::format("[fem_run] regions: {} groups, {} material entries\n",
				regions.size(), cfg.materials.size());
			return readGmshMesh(cfg.mesh.path.string(), cfg.mesh.problemType, materialsByName,
				cfg.mesh.density, cfg.mesh.hourglassStiffness, cfg.mesh.reducedIntegration);
		}();

		std::cout << std::format(
			"[fem_run] mesh:      {}\n"
			"[fem_run]   nodes={}  elements={}  dim={}  problem={}\n"
			"[fem_run]   density={:.3e}  integration={}  hourglass={:.3e}\n",
			cfg.mesh.path.string(),
			mesh.numNodes(),
			mesh.numElements(),
			mesh.dim(),
			cfg.mesh.problemTypeName,
			cfg.mesh.density,
			cfg.mesh.integrationRule,
			cfg.mesh.hourglassStiffness);

		// Step 4b. Build one field per region; evaluate Q once per Gauss point.
		auto frameFor = [](const MaterialEntry& entry, const std::string& group)
			-> std::shared_ptr<const MaterialOrientation> {
			if (entry.eulerOrientation)
				return std::make_shared<ConstantOrientation>(*entry.eulerOrientation);
			if (!entry.grainOrientations.empty())
				return std::make_shared<ConstantOrientation>(entry.grainOrientations.at(group));
			return entry.orientation;
		};
		std::vector<std::shared_ptr<const MaterialOrientation>> frames;
		if (regions.empty()) {
			frames.push_back(frameFor(cfg.materials.front(), ""));
		} else {
			for (const auto& name : mesh.regionNames()) frames.push_back(frameFor(*regions.at(name), name));
		}
		for (int e = 0; e < mesh.numElements(); ++e)
			mesh.elements()[e]->setOrientation(frames.at(mesh.elementRegion(e)));

		// ---------------------------------------------------------------------
		// Step 5. Boundary conditions. The "boundary_conditions" section was
		// kept verbatim by the parser because the existing bc_json reader
		// already understands its schema — we just dump the json back to
		// text and feed it through. compileBoundarySpec then resolves group
		// names against mesh.nodeSet() / mesh.facetSet().
		//
		// The BoundarySpec is held alive for the entire run because its
		// amplitude curves are referenced by std::function objects inside
		// the compiled BoundaryConditions.
		// ---------------------------------------------------------------------
		BoundarySpec bcSpec = parseBoundarySpecFromJsonString(
			cfg.boundarySection.dump());
		BoundaryConditions bcs = compileBoundarySpec(bcSpec, mesh);

		std::cout << std::format(
			"[fem_run] BCs:       {} fixed DOFs, {} prescribed DOFs\n",
			bcs.fixedDofs.size(),
			bcs.prescribedDisp.size());

		// ---------------------------------------------------------------------
		// Step 6. Time stepping & output configuration echo.
		// ---------------------------------------------------------------------
		TimeStepping ts;
		ts.dt   = cfg.time.dt;
		ts.tEnd = cfg.time.tEnd;
		ts.damping = cfg.time.damping;

		std::cout << std::format(
			"[fem_run] solver:    explicit-CD  dt={:.3e}  t_end={:.3f}  steps={}  damping={:.3e}\n",
			cfg.time.dt, cfg.time.tEnd, cfg.time.nSteps, ts.damping);
		std::cout << std::format(
			"[fem_run] output:    {}/{}_*.vtu  every {} steps  fields={}\n",
			cfg.output.directory.string(),
			cfg.output.stem,
			cfg.output.everyNSteps,
			fieldListString(cfg.output.fields));

		// ---------------------------------------------------------------------
		// Step 7. Wire the assembler, solver, and writer.
		// ---------------------------------------------------------------------
		SerialAssembler assembler;
		ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

		VtkWriter writer(cfg.output.directory.string(), cfg.output.stem);
		for (auto& field : cfg.output.fields) {
			if (auto* regionIds = dynamic_cast<RegionIdField*>(field.get())) regionIds->bindMesh(mesh);
		}
		writer.setCellFields(std::move(cfg.output.fields));
		solver.addObserver(std::make_shared<VtkSnapshotObserver>(
			std::move(writer), cfg.output.everyNSteps));

		// "probes" — optional CSV of scalar time series.
		if (cfg.probes) {
			std::vector<std::unique_ptr<TimeProbe>> probes;
			probes.reserve(cfg.probes->specs.size());
			for (const auto& spec : cfg.probes->specs) {
				if (!mesh.hasNodeSet(spec.nodeSet)) {
					throw std::runtime_error(std::format(
						"probe '{}' references unknown node set '{}'",
						spec.name, spec.nodeSet));
				}
				const auto& nodes = mesh.nodeSet(spec.nodeSet);
				if (spec.component >= mesh.dim()) {
					throw std::runtime_error(std::format(
						"probe '{}' component {} is out of range for {}D mesh",
						spec.name, spec.component, mesh.dim()));
				}
				std::vector<int> dofs;
				dofs.reserve(nodes.size());
				for (int n : nodes) dofs.push_back(mesh.dim() * n + spec.component);

				if (spec.type == "reaction") {
					probes.push_back(std::make_unique<ReactionForceProbe>(
						spec.name, std::move(dofs)));
				} else if (spec.type == "displacement") {
					probes.push_back(std::make_unique<DisplacementProbe>(
						spec.name, std::move(dofs)));
				}
				// JSON parser already validated the type tag, so an else
				// branch is unreachable here.
			}
			solver.addObserver(std::make_shared<TimeSeriesRecorder>(
				std::move(probes),
				cfg.probes->csvPath,
				cfg.probes->everyNSteps));
			std::cout << std::format(
				"[fem_run] probes:    {}  every {} steps  count={}\n",
				cfg.probes->csvPath.string(),
				cfg.probes->everyNSteps,
				cfg.probes->specs.size());
		}

		// ---------------------------------------------------------------------
		// Step 8. Run. Wall time is measured around solver.run() only —
		// config loading and mesh I/O are not counted, so the number reflects
		// raw inner-loop performance. Observers' finalize() (VTU collection
		// file, CSV close) runs inside solver.run() at exit.
		// ---------------------------------------------------------------------
		std::cout << "[fem_run] running...\n";
		const auto t0 = std::chrono::steady_clock::now();
		solver.run();
		const auto t1 = std::chrono::steady_clock::now();
		const double elapsedSec = std::chrono::duration<double>(t1 - t0).count();

		std::cout << std::format(
			"[fem_run] done in {:.2f} s  (avg {:.2f} us/step)\n",
			elapsedSec,
			1.0e6 * elapsedSec / std::max(1, cfg.time.nSteps));
		return 0;

	} catch (const std::exception& e) {
		std::cerr << std::format("[fem_run] ERROR: {}\n", e.what());
		return 1;
	}
}
