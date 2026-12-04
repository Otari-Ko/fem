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
//   The KEY of every entry in "materials" is the name of a Gmsh volume
//   PhysicalGroup (PhysicalSurface for 2D meshes; PhysicalVolume for 3D
//   meshes). There is NO separate assignment block — name match between
//   the gmsh group and the JSON key IS the binding.
//
//   The full policy by cardinality:
//
//     | "materials" entries | behavior                                       |
//     | ------------------- | ---------------------------------------------- |
//     | 1                   | bind to every element regardless of group name |
//     |                     | (convenience for single-material debugging)    |
//     | >= 2                | strict name match against gmsh volume groups;  |
//     |                     | every gmsh group MUST find a JSON key with the |
//     |                     | same name, and every JSON key MUST match some  |
//     |                     | gmsh group (both directions validated)         |
//     | 0                   | error                                          |
//
//   A material entry may carry an optional "orientation" object to model
//   curvilinear anisotropy (the material's stiffness axes follow a frame
//   that varies with position). Currently the analytical cylindrical field
//   is supported:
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
//   Local axes map as 1=axial, 2=circumferential, 3=radial. Orientation is
//   evaluated once per Gauss point from the reference configuration. It is
//   currently supported only with a SINGLE material entry (per-region
//   orientation needs an element->region map not yet exposed); a
//   multi-material config requesting orientation is rejected.

#include <algorithm>
#include <chrono>
#include <exception>
#include <format>
#include <iostream>
#include <map>
#include <memory>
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
#include "io/time_probe.h"
#include "io/time_series_recorder.h"
#include "io/vtk_snapshot_observer.h"
#include "io/vtk_writer.h"
#include "mesh/mesh.h"
#include "solver/explicit_cd.h"

namespace {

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
		//   1 material  → bound to every element regardless of group name
		//                 (single-material readGmshMesh path).
		//   >= 2        → strict name match against gmsh volume PhysicalGroups
		//                 (multi-material readGmshMesh path); both readGmshMesh
		//                 and Mesh ctor validate that every group has a
		//                 material and every material matches a group.
		// ---------------------------------------------------------------------
		if (cfg.materials.empty()) {
			throw std::runtime_error(
				"\"materials\" must contain at least one entry");
		}

		// ---------------------------------------------------------------------
		// Step 4. Read the Gmsh mesh and bind the materials.
		// Element type is auto-detected by readGmshMesh from
		// the .msh element types. Mesh's constructor calls Element::setMaterial
		// per element (one in the single-material path, per-region in the
		// multi-material path), then fills the per-Gauss-point reference cache.
		// ---------------------------------------------------------------------
		Mesh mesh = [&] {
			if (cfg.materials.size() == 1) {
				const MaterialEntry& mat = cfg.materials.front();
				std::cout << std::format(
					"[fem_run] material:  \"{}\"  (type={})  "
					"bound to all elements\n",
					mat.name, mat.typeName);
				return readGmshMesh(
					cfg.mesh.path.string(),
					cfg.mesh.problemType,
					mat.model,
					cfg.mesh.density,
					cfg.mesh.hourglassStiffness,
					cfg.mesh.reducedIntegration);
			} else {
				std::map<std::string, std::shared_ptr<MaterialModel>>
					materialsByName;
				for (const auto& e : cfg.materials) {
					std::cout << std::format(
						"[fem_run] material:  \"{}\"  (type={})  "
						"bound to gmsh PhysicalGroup \"{}\"\n",
						e.name, e.typeName, e.name);
					if (!materialsByName.emplace(e.name, e.model).second) {
						throw std::runtime_error(std::format(
							"duplicate material name in JSON: '{}'", e.name));
					}
				}
				return readGmshMesh(
					cfg.mesh.path.string(),
					cfg.mesh.problemType,
					materialsByName,
					cfg.mesh.density,
					cfg.mesh.hourglassStiffness,
					cfg.mesh.reducedIntegration);
			}
		}();

		std::cout << std::format(
			"[fem_run] mesh:      {}\n"
			"[fem_run]   nodes={}  elements={}  dim={}  problem={}\n"
			"[fem_run]   integration={}  hourglass={:.3e}\n",
			cfg.mesh.path.string(),
			mesh.numNodes(),
			mesh.numElements(),
			mesh.dim(),
			cfg.mesh.problemTypeName,
			cfg.mesh.integrationRule,
			cfg.mesh.hourglassStiffness);
		if (cfg.mesh.density && !cfg.mesh.nodeMass) {
			std::cout << std::format("[fem_run]   density={:.3e}\n", *cfg.mesh.density);
		}

		// ---------------------------------------------------------------------
		// Step 4b. Material-axis orientation (anisotropy).
		//
		// A material entry may carry an "orientation" field (e.g. cylindrical
		// anisotropy). Q depends only on the reference configuration, so it is
		// evaluated per Gauss point now that the mesh — and therefore every
		// element's reference cache — is built. Element::setOrientation(null)
		// is a no-op, so isotropically-oriented runs cost nothing here.
		//
		// Per-region orientation requires the element->region mapping, which
		// the Mesh does not currently expose; until it does, orientation is
		// supported only in the single-material case (one field applied to
		// every element). A multi-material config that asks for orientation is
		// rejected explicitly rather than silently ignored.
		// ---------------------------------------------------------------------
		{
			const bool anyOrientation = std::any_of(
				cfg.materials.begin(), cfg.materials.end(),
				[](const MaterialEntry& m) { return m.orientation != nullptr; });
			if (anyOrientation) {
				if (cfg.materials.size() != 1) {
					throw std::runtime_error(
						"material \"orientation\" is currently supported only "
						"with a single material entry (per-region orientation "
						"needs the element-region map, not yet exposed)");
				}
				const auto& field = cfg.materials.front().orientation;
				for (auto& elem : mesh.elements()) {
					elem->setOrientation(field);
				}
				std::cout << std::format(
					"[fem_run] orientation: material-axis field bound to all "
					"{} elements\n",
					mesh.numElements());
			}
		}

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
		BoundaryConditions bcs = compileBoundarySpec(bcSpec, mesh, cfg.mesh.problemType);

		std::cout << std::format(
			"[fem_run] BCs:       {} fixed DOFs, {} prescribed DOFs\n",
			bcs.fixedDofs.size(),
			bcs.prescribedDisp.size());
		if (!bcs.periodicClasses.empty()) {
			std::cout << std::format(
				"[fem_run] BCs:       {} periodic node classes (one anchored)\n",
				bcs.periodicClasses.size());
		}

		// ---------------------------------------------------------------------
		// Step 6. Time stepping & output configuration echo.
		// ---------------------------------------------------------------------
		TimeStepping ts;
		ts.dt   = cfg.time.dt;
		ts.tEnd = cfg.time.tEnd;
		ts.massDamping = cfg.time.massDamping;

		std::cout << std::format(
			"[fem_run] solver:    explicit-CD  dt={:.3e}  t_end={:.3f}  steps={}\n",
			cfg.time.dt, cfg.time.tEnd, cfg.time.nSteps);
		if (ts.massDamping > 0.0) {
			std::cout << std::format("[fem_run] damping:   mass-proportional coefficient={:.6e}\n",
				ts.massDamping);
		}
		std::cout << std::format(
			"[fem_run] output:    {}/{}_*.vtu  every {} steps  fields={}\n",
			cfg.output.directory.string(),
			cfg.output.stem,
			cfg.output.everyNSteps,
			fieldListString(cfg.output.fields));

		// ---------------------------------------------------------------------
		// Step 7. Wire the assembler, solver, and writer.
		// ---------------------------------------------------------------------
		SerialAssembler assembler(cfg.mesh.nodeMass);
		if (cfg.mesh.nodeMass) {
			std::cout << std::format("[fem_run] mass:      {:.6e} per node\n", *cfg.mesh.nodeMass);
		}
		ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

		VtkWriter writer(cfg.output.directory.string(), cfg.output.stem);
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
