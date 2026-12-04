#include "io/json/config.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "io/output_fields_standard.h"
#include "material/crystal_plasticity.h"
#include "material/material_orientation.h"
#ifdef FEM_HAVE_MCT
#include "material/mct_adapter.h"
#endif
#include "material/neo_hookean.h"
#include "solver/time_steps.h"

namespace fs = std::filesystem;
using nlohmann::json;

namespace {

// ---------------------------------------------------------------------------
// Section parsers (file-static helpers). Each takes the relevant JSON
// sub-object plus, when needed, the directory of the top-level config so
// relative paths can be resolved without polluting upper layers.
// ---------------------------------------------------------------------------

ProblemType parseProblemType(const std::string& s)
{
	if (s == "plane_strain")       return ProblemType::PlaneStrain;
	if (s == "plane_stress")       return ProblemType::PlaneStress;
	if (s == "axisymmetric")       return ProblemType::Axisymmetric;
	if (s == "three_dimensional")  return ProblemType::ThreeDimensional;
	throw std::invalid_argument("Unknown problem_type: '" + s + "'");
}

// Build a single MaterialModel from a JSON entry of the form
//   { "type": "...", "params": {...} }   (or "config_path" for "mct").
std::shared_ptr<MaterialModel> buildMaterial(
	const json& j, const fs::path& configDir)
{
	const std::string type = j.at("type").get<std::string>();

	if (type == "neo_hookean") {
		const auto& p = j.at("params");
		const double mu = p.at("mu").get<double>();
		const double k  = p.at("k") .get<double>();
		// Note: rho is NOT here — density is a body property under
		// "mesh.density" (see material_model.h for the rationale).
		return std::make_shared<NeoHookean>(mu, k);
	}

	if (type == "crystal_plasticity") {
		if (!j.contains("params") || !j.at("params").is_object()) {
			throw std::invalid_argument("crystal_plasticity.params must be an object");
		}
		const auto& p = j.at("params");
		const auto number = [&p](const char* name) {
			if (!p.contains(name)) {
				throw std::invalid_argument(std::format(
					"crystal_plasticity.params: missing field '{}'", name));
			}
			if (!p.at(name).is_number()) {
				throw std::invalid_argument(std::format(
					"crystal_plasticity.params: '{}' must be a number", name));
			}
			return p.at(name).get<double>();
		};
		const auto flag = [&p](const char* name) {
			if (!p.contains(name)) return false;
			if (!p.at(name).is_boolean()) {
				throw std::invalid_argument(std::format(
					"crystal_plasticity.params: '{}' must be a boolean", name));
			}
			return p.at(name).get<bool>();
		};
		// Braced initialisation evaluates left to right: errors name the first bad field.
		const CrystalPlasticityParams params{
			number("c11"), number("c12"), number("c44"),
			number("eta"), number("p"),
			number("h0"), number("tau0"), number("taus"),
			number("q"),
			flag("preserve_plastic_volume"), flag("use_elastic_slip_geometry")};
		constexpr std::array<std::string_view, 11> known{
			"c11", "c12", "c44", "eta", "p", "h0", "tau0", "taus", "q",
			"preserve_plastic_volume", "use_elastic_slip_geometry"};
		for (const auto& [key, value] : p.items()) {
			if (std::find(known.begin(), known.end(), key) == known.end()) {
				throw std::invalid_argument(std::format(
					"crystal_plasticity.params: unknown field '{}'", key));
			}
		}
		return std::make_shared<CrystalPlasticity>(params);
	}

	if (type == "mct") {
#ifdef FEM_HAVE_MCT
		// MCT adapter: external MCT JSON config under
		//   { "config_path": "..." }
		// resolved against the directory of THIS config file. The MCT
		// JSON schema (one `"models"` array of model-type / parameters
		// objects) is the same one the MCT CLI tools use.
		const auto& p = j.at("params");
		const fs::path mctConfigPath =
			configDir / p.at("config_path").get<std::string>();
		return std::make_shared<MctAdapter>(mctConfigPath);
#else
		(void)configDir;
		throw std::invalid_argument(
			"Material type 'mct' requested, but this build has no MCT "
			"support. Reconfigure with -DFEM_WITH_MCT=ON and a valid "
			"-DMCT_REPO_PATH.");
#endif
	}

	throw std::invalid_argument("Unknown material type: '" + type + "'");
}

// Build a MaterialOrientation from a material entry's optional "orientation"
// object. Returns null when the key is absent (region runs in the global
// frame). Currently only the analytical "cylindrical" field is supported:
//
//   "orientation": {
//       "type":   "cylindrical",
//       "axis":   "Z",                  // "X" | "Y" | "Z" or [ax, ay, az]
//       "origin": [0.0, 0.0, 0.0]       // a point on the axis (optional,
//   }                                   // defaults to the global origin)
//
// The local axes map as 1=radial, 2=axial, 3=circumferential — see
// CylindricalOrientation.
std::shared_ptr<const MaterialOrientation> buildOrientation(const json& jMat)
{
	if (!jMat.contains("orientation")) {
		return nullptr;
	}
	const json& j = jMat.at("orientation");
	const std::string type = j.at("type").get<std::string>();

	if (type == "cylindrical") {
		// Axis: a named global axis ("X"/"Y"/"Z") or an explicit 3-vector.
		Vector3d axis = Vector3d::UnitZ();
		const json& jAxis = j.at("axis");
		if (jAxis.is_string()) {
			const std::string a = jAxis.get<std::string>();
			if      (a == "X" || a == "x") axis = Vector3d::UnitX();
			else if (a == "Y" || a == "y") axis = Vector3d::UnitY();
			else if (a == "Z" || a == "z") axis = Vector3d::UnitZ();
			else throw std::invalid_argument(
				"orientation.axis string must be 'X', 'Y' or 'Z', got '"
				+ a + "'");
		} else {
			const auto v = jAxis.get<std::vector<double>>();
			if (v.size() != 3) {
				throw std::invalid_argument(
					"orientation.axis vector must have 3 components");
			}
			axis = Vector3d(v[0], v[1], v[2]);
		}

		Vector3d origin = Vector3d::Zero();
		if (j.contains("origin")) {
			const auto v = j.at("origin").get<std::vector<double>>();
			if (v.size() != 3) {
				throw std::invalid_argument(
					"orientation.origin vector must have 3 components");
			}
			origin = Vector3d(v[0], v[1], v[2]);
		}

		return std::make_shared<CylindricalOrientation>(axis, origin);
	}

	throw std::invalid_argument("Unknown orientation type: '" + type + "'");
}

std::vector<std::unique_ptr<OutputField>> buildOutputFields(const json& list)
{
	std::vector<std::unique_ptr<OutputField>> out;
	out.reserve(list.size());
	for (const auto& entry : list) {
		const std::string name = entry.get<std::string>();
		if      (name == "cauchy_stress") out.push_back(std::make_unique<CauchyStressField>());
		else if (name == "von_mises")     out.push_back(std::make_unique<VonMisesField>());
		else if (name == "mean_odqvist")  out.push_back(std::make_unique<MeanOdqvistField>());
		else if (name == "region_id")     out.push_back(std::make_unique<RegionIdField>());
		else throw std::invalid_argument("Unknown output field: '" + name + "'");
	}
	return out;
}

MeshConfig parseMesh(const json& j, const fs::path& configDir)
{
	MeshConfig cfg;
	cfg.path = configDir / j.at("path").get<std::string>();
	cfg.problemTypeName = j.at("problem_type").get<std::string>();
	cfg.problemType     = parseProblemType(cfg.problemTypeName);

	if (j.contains("density")) {
		cfg.density = j.at("density").get<double>();
		if (!std::isfinite(*cfg.density) || *cfg.density <= 0.0) {
			throw std::invalid_argument("mesh.density must be positive and finite");
		}
	}
	if (j.contains("node_mass")) {
		cfg.nodeMass = j.at("node_mass").get<double>();
	}
	if (j.contains("mass_from_dt") && !j.at("mass_from_dt").is_boolean())
		throw std::invalid_argument("mesh.mass_from_dt requires true or false");
	cfg.massFromDt = j.value("mass_from_dt", false);
	if (cfg.massFromDt && cfg.nodeMass) {
		throw std::invalid_argument("mesh.mass_from_dt and mesh.node_mass cannot be combined");
	}
	if (!cfg.density && !cfg.nodeMass && !cfg.massFromDt) {
		throw std::invalid_argument("mesh requires density or node_mass");
	}

	const auto& jInt = j.at("default_integration");
	cfg.integrationRule = jInt.at("rule").get<std::string>();
	if      (cfg.integrationRule == "reduced") cfg.reducedIntegration = true;
	else if (cfg.integrationRule == "full")    cfg.reducedIntegration = false;
	else throw std::invalid_argument(
		"default_integration.rule must be 'reduced' or 'full', got '"
		+ cfg.integrationRule + "'");
	cfg.hourglassStiffness = jInt.value("hourglass", 0.0);

	if (!std::isfinite(cfg.hourglassStiffness) || cfg.hourglassStiffness < 0)
		throw std::invalid_argument("default_integration.hourglass must be finite and nonnegative");
	if (!cfg.reducedIntegration && cfg.hourglassStiffness != 0.0) {
		throw std::invalid_argument(
			"default_integration.hourglass must be 0 when rule='full'");
	}
	return cfg;
}

// Read a group,phi1,Phi,phi2 CSV (Bunge angles in radians) into group → Q.
// Malformed rows, duplicate groups and missing files are config errors.
std::map<std::string, Matrix3d> readBungeCsv(const fs::path& path)
{
	std::ifstream input(path);
	if (!input) {
		throw std::invalid_argument("orientation.file: cannot open " + path.string());
	}
	std::string line;
	std::getline(input, line);
	if (line.ends_with('\r')) line.pop_back();
	if (line != "group,phi1,Phi,phi2") {
		throw std::invalid_argument(std::format(
			"{}: expected header group,phi1,Phi,phi2", path.string()));
	}
	std::map<std::string, Matrix3d> rows;
	for (int lineNumber = 2; std::getline(input, line); ++lineNumber) {
		if (line.ends_with('\r')) line.pop_back();
		if (line.empty()) continue;
		std::replace(line.begin(), line.end(), ',', ' ');
		std::istringstream row(line);
		std::string group, extra;
		double phi1, Phi, phi2;
		if (!(row >> group >> phi1 >> Phi >> phi2) || (row >> extra)) {
			throw std::invalid_argument(std::format(
				"{}:{}: expected group,phi1,Phi,phi2", path.string(), lineNumber));
		}
		if (!rows.emplace(group, eulerBungeOrientation(phi1, Phi, phi2)).second) {
			throw std::invalid_argument(std::format(
				"{}: duplicate group '{}'", path.string(), group));
		}
	}
	if (rows.empty()) {
		throw std::invalid_argument(path.string() + ": no group rows");
	}
	return rows;
}

std::vector<MaterialEntry> parseMaterials(
	const json& j, const fs::path& configDir)
{
	if (!j.is_object() || j.empty()) {
		throw std::invalid_argument(
			"\"materials\" must be a non-empty object whose keys match "
			"the gmsh volume PhysicalGroup names");
	}

	// Cardinality is NOT validated here — the parser only constructs
	// MaterialEntries. The actual binding policy (1 material → apply to
	// all regardless of names; ≥2 materials → name match against gmsh
	// volume groups; "groups" rules) is enforced by the caller (fem_run)
	// where it has access to mesh metadata.
	std::vector<MaterialEntry> out;
	out.reserve(j.size());
	for (auto it = j.begin(); it != j.end(); ++it) {
		MaterialEntry e;
		e.name        = it.key();
		e.typeName    = it.value().at("type").get<std::string>();
		e.model       = buildMaterial(it.value(), configDir);
		if (it.value().contains("groups")) {
			const auto& groups = it.value().at("groups");
			if (!groups.is_array() || groups.empty())
				throw std::invalid_argument("material.groups must be a non-empty array");
			e.groups.emplace();
			for (const auto& item : groups) {
				if (!item.is_string()) throw std::invalid_argument("material.groups entries must be strings");
				const auto name = item.get<std::string>();
				const auto star = name.find('*');
				if (name.empty() || (star != std::string::npos && star != name.size() - 1))
					throw std::invalid_argument(
						"material.groups: only exact names or a trailing '*' are supported");
				e.groups->push_back(name);
			}
		}
		const auto& material = it.value();
		if (material.contains("orientation")
			&& material.at("orientation").value("type", "") == "euler_bunge") {
			const auto& orientation = material.at("orientation");
			if (orientation.contains("angles") == orientation.contains("file"))
				throw std::invalid_argument("euler_bunge requires exactly one of angles or file");
			if (orientation.contains("angles")) {
				const auto& angles = orientation.at("angles");
				if (!angles.is_array() || angles.size() != 3)
					throw std::invalid_argument("orientation.angles must have three numbers");
				for (const auto& angle : angles)
					if (!angle.is_number()) throw std::invalid_argument("orientation.angles must be numeric");
				e.eulerOrientation = eulerBungeOrientation(
					angles[0].get<double>(), angles[1].get<double>(), angles[2].get<double>());
			} else {
				if (!orientation.at("file").is_string())
					throw std::invalid_argument("orientation.file must be a path string");
				e.grainOrientations = readBungeCsv(
					configDir / orientation.at("file").get<std::string>());
			}
		} else {
			e.orientation = buildOrientation(material);
		}
		out.push_back(std::move(e));
	}
	return out;
}

TimeConfig parseTime(const json& j)
{
	TimeConfig cfg;
	cfg.dt    = j.at("dt")   .get<double>();
	cfg.tEnd  = j.at("t_end").get<double>();
	cfg.massDamping = j.value("mass_damping", 0.0);
	if (!std::isfinite(cfg.massDamping) || cfg.massDamping < 0.0) {
		throw std::invalid_argument("time.mass_damping must be nonnegative and finite");
	}
	if (!(cfg.dt > 0.0)) {
		throw std::invalid_argument("time.dt must be positive");
	}
	if (!(cfg.tEnd > 0.0)) {
		throw std::invalid_argument("time.t_end must be positive");
	}
	if (auto damping = j.find("damping"); damping != j.end()) {
		if (!damping->is_number()) {
			throw std::invalid_argument("time.damping must be a finite non-negative number");
		}
		cfg.damping = damping->get<double>();
		if (!std::isfinite(cfg.damping) || cfg.damping < 0.0) {
			throw std::invalid_argument("time.damping must be a finite non-negative number");
		}
	}
	if (cfg.damping > 0.0 && cfg.massDamping > 0.0) {
		throw std::invalid_argument("Choose only one of time.damping and time.mass_damping");
	}
	cfg.nSteps = fixedStepCount(cfg.tEnd, cfg.dt);
	return cfg;
}

OutputConfig parseOutput(const json& j, const fs::path& configDir)
{
	OutputConfig cfg;
	cfg.directory   = configDir / j.at("directory").get<std::string>();
	cfg.stem        = j.at("stem").get<std::string>();
	cfg.everyNSteps = j.at("every_n_steps").get<int>();
	if (cfg.everyNSteps <= 0) {
		throw std::invalid_argument("output.every_n_steps must be > 0");
	}
	if (j.contains("fields")) {
		cfg.fields = buildOutputFields(j.at("fields"));
	}
	return cfg;
}

ProbesConfig parseProbes(const json& j, const fs::path& configDir)
{
	ProbesConfig cfg;
	cfg.csvPath = configDir / j.at("csv").get<std::string>();
	cfg.everyNSteps = j.at("every_n_steps").get<int>();
	if (cfg.everyNSteps <= 0) {
		throw std::invalid_argument("probes.every_n_steps must be > 0");
	}

	const auto& fields = j.at("fields");
	if (!fields.is_array() || fields.empty()) {
		throw std::invalid_argument(
			"probes.fields must be a non-empty array");
	}
	cfg.specs.reserve(fields.size());
	for (const auto& s : fields) {
		ProbeSpec spec;
		spec.type      = s.at("type").get<std::string>();
		spec.name      = s.at("name").get<std::string>();
		spec.nodeSet   = s.at("node_set").get<std::string>();
		spec.component = s.at("component").get<int>();
		if (spec.component < 0 || spec.component > 2) {
			throw std::invalid_argument(
				"probes.fields[].component must be 0, 1 or 2");
		}
		if (spec.type != "reaction" && spec.type != "displacement") {
			throw std::invalid_argument(
				"unknown probe type '" + spec.type
				+ "' — supported: reaction, displacement");
		}
		cfg.specs.push_back(std::move(spec));
	}
	return cfg;
}

} // namespace

// Bunge z-x-z: g maps sample to crystal components; Q = g^T (see config.h).
Matrix3d eulerBungeOrientation(double phi1, double Phi, double phi2)
{
	if (!std::isfinite(phi1) || !std::isfinite(Phi) || !std::isfinite(phi2)) {
		throw std::invalid_argument("orientation.angles must be finite");
	}
	const double c1 = std::cos(phi1), s1 = std::sin(phi1);
	const double c2 = std::cos(phi2), s2 = std::sin(phi2);
	const double C = std::cos(Phi), S = std::sin(Phi);
	Matrix3d g;
	g <<  c1*c2 - s1*s2*C,   s1*c2 + c1*s2*C,  s2*S,
	     -c1*s2 - s1*c2*C,  -s1*s2 + c1*c2*C,  c2*S,
	      s1*S,             -c1*S,             C;
	return g.transpose();
}

// ---------------------------------------------------------------------------
// Public entry point: parse the JSON file as a whole.
// ---------------------------------------------------------------------------
RunConfig loadRunConfig(const fs::path& configPath)
{
	RunConfig cfg;
	cfg.configPath = fs::absolute(configPath);
	cfg.configDir  = cfg.configPath.parent_path();

	json j;
	{
		std::ifstream is(cfg.configPath);
		if (!is) {
			throw std::runtime_error(
				"loadRunConfig: cannot open " + cfg.configPath.string());
		}
		try {
			is >> j;
		} catch (const json::parse_error& e) {
			throw std::runtime_error(
				"loadRunConfig: JSON parse error in "
				+ cfg.configPath.string() + ": " + e.what());
		}
	}

	cfg.mesh            = parseMesh    (j.at("mesh"),                 cfg.configDir);
	cfg.materials       = parseMaterials(j.at("materials"),           cfg.configDir);
	if (j.contains("stability")) {
		const auto& checks = j.at("stability");
		if (!checks.is_object()) throw std::invalid_argument("stability must be an object");
		for (const auto& [key, value] : checks.items()) {
			if (key == "enabled" || key == "courant" || key == "relaxation" || key == "hourglass"
				|| key == "quasistatic" || key == "smooth_start") {
				if (!value.is_boolean()) throw std::invalid_argument("stability." + key + " requires true or false");
			} else if (key != "hourglass_limit" && key != "rise_time" && key != "travel_length"
				&& key != "external_wave_modulus") {
				throw std::invalid_argument("Unknown stability option: " + key);
			}
		}
		auto& s = cfg.stability;
		s.enabled = checks.value("enabled", true);
		s.courant = checks.value("courant", true);
		s.relaxation = checks.value("relaxation", true);
		s.hourglass = checks.value("hourglass", true);
		s.quasistatic = checks.value("quasistatic", true);
		s.smoothStart = checks.value("smooth_start", true);
		auto positive = [&](const char* key) -> std::optional<double> {
			if (!checks.contains(key)) return {};
			const auto& v = checks.at(key);
			if (!v.is_number() || !std::isfinite(v.get<double>()) || !(v.get<double>() > 0))
				throw std::invalid_argument(std::string("stability.") + key + " must be finite and positive");
			return v.get<double>();
		};
		s.hourglassLimit = positive("hourglass_limit").value_or(0.1);
		s.riseTime = positive("rise_time");
		s.travelLength = positive("travel_length");
		s.externalModulus = positive("external_wave_modulus");
	}
	cfg.boundarySection = j.at("boundary_conditions");  // raw, bc_json digests it
	cfg.time            = parseTime    (j.at("time"));
	cfg.output          = parseOutput  (j.at("output"), cfg.configDir);
	if (j.contains("probes")) {
		cfg.probes = parseProbes(j.at("probes"), cfg.configDir);
	}

	return cfg;
}
