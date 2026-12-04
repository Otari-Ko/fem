#pragma once

#include <filesystem>
#include <memory>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "core/problem_type.h"
#include "solver/stability.h"
#include "io/output_field.h"
#include "material/material_model.h"
#include "material/material_orientation.h"

// Top-level configuration for the fem_run CLI driver, parsed from a single
// JSON file. The full schema (with examples) is documented at the top of
// apps/fem_run.cpp; this header only declares the typed in-memory result.
//
// Design points:
//
//   * The parser is a pure transformation from JSON text to typed C++
//     objects. It does no I/O echo and no solver setup — that work lives
//     in fem_run.cpp where it stays linear and easy to read.
//   * Every path in the source JSON is resolved against the directory of
//     the JSON file (NOT the process working directory). The resolved
//     absolute paths land in the structs below.
//   * The "raw" JSON section for boundary conditions is preserved verbatim
//     (boundarySection) because the existing bc_json.h parser already
//     speaks that schema fluently — there is no value in re-parsing it
//     into yet another typed view here.
//   * Sections that own move-only resources (OutputConfig holds
//     unique_ptr<OutputField>; MaterialEntry holds shared_ptr) make
//     RunConfig itself move-only by default — pass it by value or move
//     into the consumer.

// Material schema: neo_hookean {mu,k}; mct {config_path};
// crystal_plasticity {c11,c12,c44,eta,p,h0,tau0,taus,q} under "params".
// The nine crystal-plasticity numbers are required and must be finite.
// Optional booleans preserve_plastic_volume and use_elastic_slip_geometry
// default to false.
// Stresses use consistent caller units (examples: MPa), eta uses seconds,
// p and q are dimensionless. Constructor checks: c11 > c12, c44 > 0,
// eta > 0, p > 0, h0 >= 0, taus > tau0 > 0, q >= 0.

// Mesh-section configuration.
struct MeshConfig {
	// Absolute, resolved against the directory of the JSON config.
	std::filesystem::path path;

	// Parsed kinematic assumption used to extend 2D F to 3x3.
	ProblemType problemType;

	// Original spelling from the JSON ("plane_strain" / "plane_stress" /
	// "axisymmetric" / "three_dimensional"), kept for echo.
	std::string problemTypeName;

	// Reference mass density rho_0 (kg/m^3 in SI). Single body-level
	// scalar; lives in the mesh section because it is a body property,
	// not a constitutive law (see material_model.h).
	std::optional<double> density;
	// If set, this mass is used at every node in place of element mass assembly.
	std::optional<double> nodeMass;
	bool massFromDt = false;

	// true  ⇒ 1-point Gauss + hourglass control;
	// false ⇒ 2x2 (Quad4) / 2x2x2 (Hex8) full integration.
	bool reducedIntegration;

	// Original spelling from the JSON ("reduced" / "full"), kept for echo.
	std::string integrationRule;

	// Ganzenmueller penalty stiffness for 1-pt rules; ignored when
	// reducedIntegration is false.
	double hourglassStiffness;
};

// One entry from the "materials" map, after type-discrimination dispatch.
struct MaterialEntry {
	// Map key from the JSON. Doubles as the gmsh volume PhysicalGroup name
	// the material binds to (see apps/fem_run.cpp / CLAUDE.md for the
	// "name match is the binding" convention), unless "groups" is given.
	std::string name;

	// Type tag verbatim from the JSON ("neo_hookean", "mct", ...). Kept
	// for echo and for the v1 single-material echo line.
	std::string typeName;

	// The constructed material instance. shared_ptr because the same model
	// is intended to be passed to every Element it binds to via
	// Element::setMaterial.
	std::shared_ptr<MaterialModel> model;

	// Optional material-axis orientation field for this region, built from
	// the entry's "orientation" object (e.g. cylindrical anisotropy). Null
	// when the JSON entry has no "orientation" key — the region then runs
	// in the global frame. Bound to the region's elements via
	// Element::setOrientation after the mesh is built.
	std::shared_ptr<const MaterialOrientation> orientation;

	// Optional "groups": exact group names or trailing-star prefixes.
	// Absent keeps the legacy name-match binding (see apps/fem_run.cpp).
	std::optional<std::vector<std::string>> groups;

	// "euler_bunge" orientation, used instead of `orientation`: one frame Q
	// for the whole entry ("angles"), or one per group name ("file").
	std::optional<Matrix3d> eulerOrientation;
	std::map<std::string, Matrix3d> grainOrientations;
};

// Time-stepping section + its derived nSteps.
struct TimeConfig {
	double dt;
	double tEnd;

	// Number of full steps reported by the CLI and used by the integrator.
	int    nSteps;

	// Optional time.damping, finite and non-negative [1/time].
	double damping = 0.0;
	// Optional time.mass_damping for the displacement-increment scheme [1/time].
	double massDamping = 0.0;
};

// Output section — VTK directory / stem / field list, with directory
// resolved to an absolute path.
struct OutputConfig {
	std::filesystem::path directory;
	std::string           stem;
	int                   everyNSteps;
	std::vector<std::unique_ptr<OutputField>> fields;
};

// One scalar / vector probe entry. The parser only records WHAT to
// extract (probe type + node-set name + component); resolution to
// concrete DOFs and TimeProbe construction happens in fem_run after the
// mesh is loaded — that is the layer that owns mesh.nodeSet(...).
struct ProbeSpec {
	// "reaction" | "displacement" (extensible — add a new branch in
	// fem_run when adding a new probe class).
	std::string type;

	// Column name written into the CSV header. Free-form; conventionally
	// includes the boundary name (e.g. "F_top_y").
	std::string name;

	// Mesh-side node set the probe is evaluated over. Must already exist
	// at the time fem_run resolves it (usually a gmsh Physical[Edge|
	// Surface|Volume] name).
	std::string nodeSet;

	// Cartesian component, 0..dim-1 (x=0, y=1, z=2). Currently every
	// probe collapses to a scalar by summing the chosen component across
	// the node set, but the field is kept on the spec so we don't have
	// to extend the schema later when adding vector-output probes.
	int component = 0;
};

// "probes" section — optional. When present, fem_run builds a
// TimeSeriesRecorder observer that writes the listed probes into a CSV
// at the supplied stride. Absent → no time-series output is emitted.
struct ProbesConfig {
	// Absolute, resolved against the directory of the JSON config.
	std::filesystem::path csvPath;

	// Sample every N steps. Must be > 0. Step 0 (initial state) is
	// always included regardless of stride — that anchors the CSV.
	int everyNSteps;

	std::vector<ProbeSpec> specs;
};

// Aggregate: every section of the parsed JSON, ready for fem_run to
// hand into mesh/assembler/solver/writer.
//
// Material-binding policy is enforced by the consumer (fem_run), NOT here:
//
//   1 entry  → applied to every element regardless of gmsh group names.
//              Lets you debug a multi-region mesh with one homogeneous
//              material without renaming gmsh groups.
//   ≥ 2      → strict name match against gmsh volume groups (every group
//              must find a JSON entry with the matching key). Currently
//              raises a runtime error: per-element group tags from
//              readGmshMesh are still on the roadmap.
struct RunConfig {
	std::filesystem::path configPath;          // absolute
	std::filesystem::path configDir;           // configPath.parent_path()

	MeshConfig                  mesh;
	StabilityOptions             stability;
	std::vector<MaterialEntry>  materials;     // ≥ 1 entry; cardinality
	                                            // policy enforced by caller
	nlohmann::json              boundarySection; // raw, fed to bc_json
	TimeConfig                  time;
	OutputConfig                output;
	std::optional<ProbesConfig> probes;        // unset = no CSV output
};

// Load a fem_run JSON config from disk and parse every section. Throws
// std::invalid_argument with a human-readable message on any schema
// violation; throws std::runtime_error if the file itself cannot be read.
//
// The returned RunConfig is move-only.
RunConfig loadRunConfig(const std::filesystem::path& configPath);

// Finite Bunge z-x-z angles [rad] -> crystal axes as global columns Q = g^T.
Matrix3d eulerBungeOrientation(double phi1, double Phi, double phi2);
