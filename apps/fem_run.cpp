// fem_run — single-file driver for the FEM solver.
//
// Usage:  fem_run <config.json>
//         fem_run <config.json> --check-boundaries
//         fem_run <config.json> --estimate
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
//   Optional "groups" binds one entry to many groups (e.g. polycrystal
//   grains): exact names or a trailing-star prefix, "groups": ["grain_*"].
//   If ANY entry has "groups", binding is strict for all entries: an entry
//   without "groups" binds to the group named by its key, every rule must
//   match a group, and every volume group must belong to exactly one entry.
//
//   A material entry may carry an optional "orientation" object to model
//   curvilinear anisotropy (the material's stiffness axes follow a frame
//   that varies with position). The analytical cylindrical field:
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
//   Local axes map as 1=radial, 2=axial, 3=circumferential.
//
//   Constant crystal axes from Bunge z-x-z Euler angles [rad]:
//
//     "orientation": { "type": "euler_bunge", "angles": [phi1, Phi, phi2] }
//     "orientation": { "type": "euler_bunge", "file": "grains.csv" }
//
//   "angles" gives one frame to every group of the entry; "file" gives one
//   frame per group (CSV header group,phi1,Phi,phi2; every bound group needs
//   exactly one row, and every row must name a bound group). A sole entry
//   without "groups" applies its file to all volume groups by name.
//
//   Orientation is evaluated once per Gauss point from the reference
//   configuration and is supported with one or several material entries.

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
#include <string_view>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "io/loading_check.h"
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
#include "solver/step_observer.h"

namespace {

// Map every volume group of the mesh to the entry that owns it (header
// policy, strict mode). Rules ending in '*' are prefixes; an entry without
// "groups" owns the group named by its key, or, as a sole entry with an
// orientation file, every group. Throws listing all binding problems.
std::map<std::string, const MaterialEntry*> resolveMaterialGroups(
	const std::vector<MaterialEntry>& materials,
	const std::vector<std::string>& groups, const std::set<std::string>& emptyGroups)
{
	const bool soleFile = materials.size() == 1 && !materials.front().groups
		&& !materials.front().grainOrientations.empty();
	std::map<std::string, const MaterialEntry*> owners;
	std::vector<std::string> errors;
	if (groups.empty()) errors.push_back("mesh has no volume PhysicalGroups");

	for (const auto& material : materials) {
		const bool prefixRules = soleFile || material.groups.has_value();
		const auto rules = soleFile ? std::vector<std::string>{"*"}
			: material.groups.value_or(std::vector<std::string>{material.name});
		for (const auto& rule : rules) {
			const bool prefix = prefixRules && rule.ends_with('*');
			const auto stem = prefix ? rule.substr(0, rule.size() - 1) : rule;
			bool matched = false;
			for (const auto& group : groups) {
				if (prefix ? !group.starts_with(stem) : group != stem) continue;
				matched = true;
				if (emptyGroups.contains(group) && !material.grainOrientations.empty()
					&& !material.grainOrientations.contains(group)) continue;
				const auto [it, inserted] = owners.emplace(group, &material);
				if (!inserted && it->second != &material) {
					errors.push_back(std::format(
						"group '{}' assigned to '{}' and '{}'",
						group, it->second->name, material.name));
				}
			}
			if (!matched) {
				errors.push_back(std::format(
					"rule '{}' of '{}' matches no group", rule, material.name));
			}
		}
	}
	for (const auto& group : groups) {
		if (!emptyGroups.contains(group) && !owners.contains(group)) {
			errors.push_back(std::format("group '{}' has no material", group));
		}
	}

	// An orientation file must cover exactly the groups its entry owns.
	for (const auto& material : materials) {
		if (material.grainOrientations.empty()) continue;
		for (const auto& [group, owner] : owners) {
			if (owner == &material && !material.grainOrientations.contains(group)) {
				errors.push_back(std::format(
					"no orientation row for group '{}' of '{}'", group, material.name));
			}
		}
		for (const auto& row : material.grainOrientations) {
			const auto it = owners.find(row.first);
			if (it == owners.end() || it->second != &material) {
				errors.push_back(std::format(
					"orientation row '{}' of '{}' names a group it does not own",
					row.first, material.name));
			}
		}
	}

	if (!errors.empty()) {
		std::string message = "material group binding:";
		for (const auto& error : errors) message += "\n  " + error;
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

using Clock = std::chrono::steady_clock;

double secondsSince(Clock::time_point start)
{
	return std::chrono::duration<double>(Clock::now() - start).count();
}

// Use the initial write as a proxy if the sample never reaches the output stride.
struct TimedOutput {
	std::shared_ptr<StepObserver> observer;
	int stride;
	double initialSeconds = 0.0;
	double recurringSeconds = 0.0;
	int recurringSamples = 0;

	void record(int step, double t, const StepContext& ctx)
	{
		const auto start = Clock::now();
		observer->onStep(step, t, ctx);
		if (step == 0) {
			initialSeconds = secondsSince(start);
		} else if (step % stride == 0) {
			recurringSeconds += secondsSince(start);
			++recurringSamples;
		}
	}

	double remainingSeconds(int totalSteps) const
	{
		const int remainingWrites = totalSteps / stride - recurringSamples;
		const double secondsPerWrite = recurringSamples ? recurringSeconds / recurringSamples : initialSeconds;
		return remainingWrites * secondsPerWrite;
	}
};

int estimateRuntime(ExplicitCDSolver& solver, std::vector<TimedOutput>& outputs,
	int sampledSteps, int totalSteps, Clock::time_point launch)
{
	double integrationSeconds = 0.0;
	auto stepStart = Clock::now();
	solver.addObserver(std::make_shared<LambdaObserver>(
		[&](int step, double t, const StepContext& ctx) {
			if (step > 0) integrationSeconds += secondsSince(stepStart);
			for (auto& output : outputs) output.record(step, t, ctx);
			stepStart = Clock::now();
		}));
	solver.run();
	for (const auto& output : outputs) output.observer->finalize();

	const double sampleSeconds = secondsSince(launch);
	double estimateSeconds = sampleSeconds + (totalSteps - sampledSteps) * (integrationSeconds / sampledSteps);
	for (const auto& output : outputs) estimateSeconds += output.remainingSeconds(totalSteps);
	std::cout << std::format(
		"[fem_run] estimate: sampled_steps={} total_steps={} sample_seconds={:.9e} estimated_seconds={:.9e}\n",
		sampledSteps, totalSteps, sampleSeconds, estimateSeconds);
	return 0;
}

} // namespace

// =============================================================================
// main — every meaningful step is a numbered block with its own echo line.
// =============================================================================
int main(int argc, char** argv)
{
	const auto launch = Clock::now();
	try {
		// ---------------------------------------------------------------------
		// Step 1. Parse the JSON config path and optional timing mode.
		// ---------------------------------------------------------------------
		const bool estimating = argc == 3 && std::string_view(argv[2]) == "--estimate";
		const bool checkingBoundaries = argc == 3 && std::string_view(argv[2]) == "--check-boundaries";
		const bool checkingStability = argc == 3 && std::string_view(argv[2]) == "--check-stability";
		const bool reportingMass = (argc == 3 || argc == 4) && std::string_view(argv[2]) == "--inspect-mass";
		if (argc != 2 && !estimating && !checkingBoundaries && !checkingStability && !reportingMass) {
			std::cerr << std::format("usage: {} <config.json> [--estimate | --check-boundaries | --check-stability | --inspect-mass [node-tag]]\n",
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
		//   "groups" or an orientation file → the group names are read from
		//                 the mesh first and resolveMaterialGroups maps each
		//                 group to its entry (multi-material path).
		// ---------------------------------------------------------------------
		if (cfg.materials.empty()) {
			throw std::runtime_error(
				"\"materials\" must contain at least one entry");
		}
		const bool strictGroups = std::any_of(
			cfg.materials.begin(), cfg.materials.end(),
			[](const MaterialEntry& m) {
				return m.groups.has_value() || !m.grainOrientations.empty();
			});

		// Region name → owning entry; empty selects the single-material path.
		std::map<std::string, const MaterialEntry*> regions;
		if (strictGroups) {
			std::set<std::string> emptyGroups;
			const auto names = readGmshVolumeGroupNames(cfg.mesh.path.string(), cfg.mesh.problemType, &emptyGroups);
			regions = resolveMaterialGroups(cfg.materials, names, emptyGroups);
		} else if (cfg.materials.size() > 1) {
			for (const auto& e : cfg.materials) regions.emplace(e.name, &e);
		}

		// ---------------------------------------------------------------------
		// Step 4. Read the Gmsh mesh and bind the materials.
		// Element type is auto-detected by readGmshMesh from
		// the .msh element types. Mesh's constructor calls Element::setMaterial
		// per element (one in the single-material path, per-region in the
		// multi-material path), then fills the per-Gauss-point reference cache.
		// ---------------------------------------------------------------------
		Mesh mesh = [&] {
			if (regions.empty()) {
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
				for (const auto& [group, e] : regions) {
					materialsByName.emplace(group, e->model);
				}
				for (const auto& e : cfg.materials) {
					const auto count = std::count_if(regions.begin(), regions.end(),
						[&e](const auto& r) { return r.second == &e; });
					std::cout << std::format(
						"[fem_run] material:  \"{}\"  (type={})  "
						"bound to {} gmsh PhysicalGroup(s)\n",
						e.name, e.typeName, count);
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
		// A material entry may carry an "orientation" field (cylindrical or
		// Euler angles). Q depends only on the reference configuration, so it
		// is evaluated per Gauss point now that the mesh — and therefore every
		// element's reference cache — is built. Element::setOrientation(null)
		// is a no-op, so isotropically-oriented runs cost nothing here.
		//
		// One frame per mesh region, shared by all elements of the region:
		// mesh.elementRegion(e) indexes mesh.regionNames() (or is 0 in the
		// single-material path).
		// ---------------------------------------------------------------------
		{
			auto frameFor = [](const MaterialEntry& entry, const std::string& group)
				-> std::shared_ptr<const MaterialOrientation> {
				if (entry.eulerOrientation) {
					return std::make_shared<ConstantOrientation>(*entry.eulerOrientation);
				}
				if (!entry.grainOrientations.empty()) {
					return std::make_shared<ConstantOrientation>(
						entry.grainOrientations.at(group));
				}
				return entry.orientation;
			};
			std::vector<std::shared_ptr<const MaterialOrientation>> frames;
			if (regions.empty()) {
				frames.push_back(frameFor(cfg.materials.front(), ""));
			} else {
				for (const auto& name : mesh.regionNames()) {
					frames.push_back(frameFor(*regions.at(name), name));
				}
			}
			for (int e = 0; e < mesh.numElements(); ++e) {
				mesh.elements()[e]->setOrientation(frames.at(mesh.elementRegion(e)));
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
		if (checkingBoundaries) return 0;

		// ---------------------------------------------------------------------
		// Step 6. Time stepping & output configuration echo.
		// ---------------------------------------------------------------------
		TimeStepping ts;
		ts.dt   = cfg.time.dt;
		ts.tEnd = cfg.time.tEnd;
		ts.damping = cfg.time.damping;
		ts.massDamping = cfg.time.massDamping;
		const int sampledSteps = std::min(cfg.time.nSteps, 2);
		if (estimating) {
			if (sampledSteps < 1) throw std::invalid_argument("The estimate requires at least one integration step.");
			if (cfg.time.nSteps > sampledSteps) ts.tEnd = sampledSteps * ts.dt;
		}

		std::cout << std::format(
			"[fem_run] solver:    explicit-CD  dt={:.3e}  t_end={:.3f}  steps={}  damping={:.3e}  mass_damping={:.3e}\n",
			cfg.time.dt, ts.tEnd, estimating ? sampledSteps : cfg.time.nSteps, ts.damping, ts.massDamping);
		std::cout << std::format(
			"[fem_run] output:    {}/{}_*.vtu  every {} steps  fields={}\n",
			cfg.output.directory.string(),
			cfg.output.stem,
			cfg.output.everyNSteps,
			fieldListString(cfg.output.fields));

		// ---------------------------------------------------------------------
		// Step 7. Wire the assembler, solver, and writer.
		// ---------------------------------------------------------------------
		SerialAssembler plain(cfg.mesh.nodeMass);
		std::unique_ptr<StabilityAssembler> monitored;
		if (cfg.stability.enabled || cfg.mesh.massFromDt || reportingMass) {
			auto options = cfg.stability;
			if (reportingMass) options.enabled = false;
			monitored = std::make_unique<StabilityAssembler>(mesh, options, ts.dt,
				cfg.mesh.massFromDt, cfg.mesh.nodeMass, cfg.mesh.problemType);
			if (reportingMass) {
				const auto& m = monitored->masses();
				nlohmann::json result{{"total", m.sum()/mesh.dim()}, {"minimum", m.minCoeff()}, {"maximum", m.maxCoeff()}};
				if (argc == 4) {
					const int tag = std::stoi(argv[3]);
					if (auto index = mesh.indexForNodeTag(tag)) result["node_mass"] = m[*index * mesh.dim()];
				}
				std::cout << "[fem_run] nodal_mass " << result.dump() << '\n';
				return 0;
			}
			const auto rise = checkLoadingHistory(cfg, bcSpec);
			if (options.enabled && options.quasistatic && rise) monitored->checkLoadingTime(*rise);
		}
		if (checkingStability) {
			if (!cfg.stability.enabled) throw std::invalid_argument("STABILITY checks are disabled");
			std::cout << "[fem_run] STABILITY preflight passed\n";
			return 0;
		}
		if (cfg.mesh.nodeMass) {
			std::cout << std::format("[fem_run] mass:      {:.6e} per node\n", *cfg.mesh.nodeMass);
		}
		ExplicitCDSolver solver(mesh, monitored ? static_cast<Assembler&>(*monitored) : plain, std::move(bcs), ts);
		if (cfg.stability.enabled) solver.addObserver(std::make_shared<LambdaObserver>(
			[](int step, double t, const StepContext& ctx) {
				if (!ctx.mesh.u().allFinite() || !ctx.mesh.v().allFinite() || !ctx.mesh.a().allFinite()
					|| !ctx.fInt.allFinite() || !ctx.fExt.allFinite())
					throw std::domain_error(std::format("STABILITY STOP step={} t={} NONFINITE nodal state or forces", step,t));
			}));
		std::vector<TimedOutput> timedOutputs;
		auto addOutput = [&](std::shared_ptr<StepObserver> output, int stride) {
			if (estimating) timedOutputs.push_back({std::move(output), stride});
			else solver.addObserver(std::move(output));
		};

		// Report accepted steps before the observers that write result files.
		if (!estimating) solver.addObserver(std::make_shared<LambdaObserver>(
			[nSteps = cfg.time.nSteps, last = std::chrono::steady_clock::time_point{}]
			(int step, double t, const StepContext&) mutable {
				const auto now = std::chrono::steady_clock::now();
				if (step > 1 && step != nSteps && now - last < std::chrono::seconds(1)) return;
				last = now;
				std::cout << std::format("[fem_run] progress: step={}/{} t={:.16e}\n", step, nSteps, t)
					<< std::flush;
			}));

		VtkWriter writer(cfg.output.directory.string(), cfg.output.stem);
		for (auto& field : cfg.output.fields) {
			if (auto* regionIds = dynamic_cast<RegionIdField*>(field.get())) regionIds->bindMesh(mesh);
		}
		writer.setCellFields(std::move(cfg.output.fields));
		addOutput(std::make_shared<VtkSnapshotObserver>(
			std::move(writer), cfg.output.everyNSteps), cfg.output.everyNSteps);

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
			addOutput(std::make_shared<TimeSeriesRecorder>(
				std::move(probes),
				cfg.probes->csvPath,
				cfg.probes->everyNSteps), cfg.probes->everyNSteps);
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
		std::cout << "[fem_run] running...\n" << std::flush;
		if (estimating) return estimateRuntime(solver, timedOutputs, sampledSteps, cfg.time.nSteps, launch);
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
