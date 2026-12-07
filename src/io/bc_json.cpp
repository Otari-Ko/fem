#include "io/bc_json.h"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include "bc/amplitude_curve.h"

using nlohmann::json;

namespace {

// Read a 3-component value from JSON. Accepts either:
//   * a scalar (broadcast: only the components flagged in `fixed` are used);
//   * a 3-element array of numbers.
// Components that are not flagged in `fixed` may still hold zero — they will
// be ignored downstream by compileBoundarySpec.
Vector3d readVector3(const json& j, const std::array<bool, 3>& fixed)
{
	Vector3d v = Vector3d::Zero();
	if (j.is_number()) {
		const double s = j.get<double>();
		for (int d = 0; d < 3; ++d) {
			if (fixed[d]) {
				v[d] = s;
			}
		}
	} else if (j.is_array() && j.size() == 3) {
		for (int d = 0; d < 3; ++d) {
			v[d] = j[d].get<double>();
		}
	} else {
		throw std::invalid_argument(
			"BoundarySpec JSON: 'value' must be a scalar or a 3-element array");
	}
	return v;
}

Vector3d readVector3Plain(const json& j)
{
	if (!j.is_array() || j.size() != 3) {
		throw std::invalid_argument(
			"BoundarySpec JSON: nodalForce 'value' must be a 3-element array");
	}
	Vector3d v;
	for (int d = 0; d < 3; ++d) {
		v[d] = j[d].get<double>();
	}
	return v;
}

std::array<bool, 3> readFixed(const json& j)
{
	if (!j.is_array()) {
		throw std::invalid_argument(
			"BoundarySpec JSON: 'fix' must be an array of component names");
	}
	std::array<bool, 3> fixed = {false, false, false};
	for (const auto& entry : j) {
		const std::string s = entry.get<std::string>();
		if (s == "x") {
			fixed[0] = true;
		} else if (s == "y") {
			fixed[1] = true;
		} else if (s == "z") {
			fixed[2] = true;
		} else {
			throw std::invalid_argument(
				"BoundarySpec JSON: unknown component '" + s
				+ "' in 'fix' (expected x, y, or z)");
		}
	}
	return fixed;
}

std::unique_ptr<AmplitudeCurve> parseAmplitude(const json& j)
{
	const std::string type = j.at("type").get<std::string>();
	if (type == "constant") {
		return std::make_unique<ConstantAmplitude>(j.at("value").get<double>());
	}
	if (type == "ramp") {
		return std::make_unique<RampAmplitude>(
			j.at("t0").get<double>(),
			j.at("t1").get<double>(),
			j.at("v0").get<double>(),
			j.at("v1").get<double>());
	}
	if (type == "table") {
		const auto& pts = j.at("points");
		if (!pts.is_array() || pts.empty()) {
			throw std::invalid_argument(
				"BoundarySpec JSON: amplitude 'table' requires non-empty 'points'");
		}
		std::vector<std::pair<double, double>> points;
		points.reserve(pts.size());
		for (const auto& p : pts) {
			if (!p.is_array() || p.size() != 2) {
				throw std::invalid_argument(
					"BoundarySpec JSON: each 'table' point must be a [t, v] pair");
			}
			points.emplace_back(p[0].get<double>(), p[1].get<double>());
		}
		return std::make_unique<TableAmplitude>(std::move(points));
	}
	if (type == "sine") {
		return std::make_unique<SineAmplitude>(
			j.at("omega").get<double>(),
			j.at("phase").get<double>(),
			j.at("amp").get<double>());
	}
	if (type == "one_minus_cos") {
		if (!j.contains("T") || !j.at("T").is_number()) {
			throw std::invalid_argument("BoundarySpec JSON: one_minus_cos requires a numeric period T");
		}
		return std::make_unique<OneMinusCosAmplitude>(j.at("T").get<double>());
	}
	if (type == "user") {
		// Optional "params" object — flat <string, double> map forwarded to
		// UserAmplitude. The formula itself is hand-written in
		// UserAmplitude::evaluate (src/bc/amplitude_curve.cpp).
		std::unordered_map<std::string, double> params;
		if (j.contains("params")) {
			const auto& ps = j.at("params");
			if (!ps.is_object()) {
				throw std::invalid_argument(
					"BoundarySpec JSON: amplitude 'user' 'params' must be an object "
					"of <name>: <number> pairs");
			}
			for (auto it = ps.begin(); it != ps.end(); ++it) {
				if (!it.value().is_number()) {
					throw std::invalid_argument(
						"BoundarySpec JSON: amplitude 'user' param '"
						+ it.key() + "' must be a number");
				}
				params.emplace(it.key(), it.value().get<double>());
			}
		}
		return std::make_unique<UserAmplitude>(std::move(params));
	}
	throw std::invalid_argument(
		"BoundarySpec JSON: unknown amplitude type '" + type + "'");
}

const AmplitudeCurve* resolveAmplitude(
	const std::string& name, const json& definitions, BoundarySpec& spec,
	std::unordered_set<std::string>& resolving)
{
	if (const auto it = spec.amplitudes.find(name); it != spec.amplitudes.end()) {
		return it->second.get();
	}
	if (!resolving.insert(name).second) {
		throw std::invalid_argument("BoundarySpec JSON: cyclic amplitude sum at '" + name + "'");
	}
	const auto& definition = definitions.at(name);
	std::unique_ptr<AmplitudeCurve> curve;
	if (definition.at("type") == "sum") {
		const auto terms = definition.value("curves", json::array());
		if (!terms.is_array() || terms.size() < 2) {
			throw std::invalid_argument("BoundarySpec JSON: amplitude sum '" + name
				+ "' requires at least two curve names");
		}
		std::vector<const AmplitudeCurve*> resolved;
		std::unordered_set<std::string> names;
		for (const auto& term : terms) {
			const auto* termName = term.get_ptr<const std::string*>();
			if (!termName || termName->empty() || !definitions.contains(*termName)
				|| !names.insert(*termName).second) {
				throw std::invalid_argument("BoundarySpec JSON: amplitude sum '" + name
					+ "' requires distinct existing curve names, got " + term.dump());
			}
			resolved.push_back(resolveAmplitude(*termName, definitions, spec, resolving));
		}
		curve = std::make_unique<SumAmplitude>(std::move(resolved));
	} else {
		curve = parseAmplitude(definition);
	}
	resolving.erase(name);
	return spec.amplitudes.emplace(name, std::move(curve)).first->second.get();
}

} // namespace

BoundarySpec parseBoundarySpecFromJsonString(const std::string& jsonText)
{
	json doc = json::parse(jsonText);
	BoundarySpec spec;

	if (doc.contains("amplitudes")) {
		const auto& amps = doc.at("amplitudes");
		if (!amps.is_object()) {
			throw std::invalid_argument(
				"BoundarySpec JSON: 'amplitudes' must be an object keyed by name");
		}
		std::unordered_set<std::string> resolving;
		for (auto it = amps.begin(); it != amps.end(); ++it) {
			resolveAmplitude(it.key(), amps, spec, resolving);
		}
	}

	if (!doc.contains("boundary")) {
		throw std::invalid_argument(
			"BoundarySpec JSON: top-level 'boundary' array is required");
	}
	const auto& bcs = doc.at("boundary");
	if (!bcs.is_array()) {
		throw std::invalid_argument(
			"BoundarySpec JSON: 'boundary' must be an array");
	}

	for (const auto& bc : bcs) {
		const std::string kind = bc.at("kind").get<std::string>();
		if (kind == "periodic") {
			if (spec.periodic) {
				throw std::invalid_argument("BoundarySpec JSON: only one periodic BC is allowed");
			}
			PeriodicBc periodic;
			const auto& h = bc.at("H");
			if (!h.is_array() || (h.size() != 2 && h.size() != 3)) {
				throw std::invalid_argument("BoundarySpec JSON: periodic H must be a 2 by 2 or 3 by 3 matrix");
			}
			const int dim = static_cast<int>(h.size());
			periodic.H.resize(dim, dim);
			for (int row = 0; row < dim; ++row) {
				if (!h[row].is_array() || h[row].size() != h.size()) {
					throw std::invalid_argument("BoundarySpec JSON: periodic H must be square");
				}
				for (int col = 0; col < dim; ++col) {
					periodic.H(row, col) = h[row][col].get<double>();
				}
			}
			periodic.amplitudeName = bc.at("amplitude").get<std::string>();
			if (periodic.amplitudeName.empty()) {
				throw std::invalid_argument("BoundarySpec JSON: periodic BC requires a named amplitude");
			}
			if (bc.contains("tolerance")) {
				periodic.tolerance = bc.at("tolerance").get<double>();
			}
			spec.periodic = std::move(periodic);
			continue;
		}
		const std::string group = bc.at("group").get<std::string>();
		const std::string ampName = bc.contains("amplitude")
			? bc.at("amplitude").get<std::string>()
			: std::string{};

		if (kind == "dirichlet") {
			DirichletBc d;
			d.groupName = group;
			d.fixed = readFixed(bc.at("fix"));
			d.baseValue = bc.contains("value")
				? readVector3(bc.at("value"), d.fixed)
				: Vector3d::Zero();
			d.amplitudeName = ampName;
			if (bc.contains("coordinate_scale")) {
				const auto& scale = bc.at("coordinate_scale");
				const std::string name = scale.at("axis").get<std::string>();
				const auto axis = std::string("xyz").find(name);
				const double origin = scale.value("origin", 0.0);
				const double length = scale.at("length").get<double>();
				if (name.size() != 1 || axis == std::string::npos
					|| !std::isfinite(origin) || !std::isfinite(length) || length <= 0.0) {
					throw std::invalid_argument(
						"BoundarySpec JSON: coordinate_scale requires axis x, y, or z, "
						"a finite origin, and a positive finite length");
				}
				d.coordinateScale = DirichletBc::CoordinateScale{static_cast<int>(axis), origin, length};
			}
			spec.dirichlet.push_back(std::move(d));
		} else if (kind == "pressure") {
			PressureBc p;
			p.groupName = group;
			p.baseValue = bc.at("value").get<double>();
			p.amplitudeName = ampName;
			spec.pressure.push_back(std::move(p));
		} else if (kind == "nodalForce") {
			NodalForceBc f;
			f.groupName = group;
			f.baseValue = readVector3Plain(bc.at("value"));
			f.amplitudeName = ampName;
			spec.nodalForce.push_back(std::move(f));
		} else {
			throw std::invalid_argument(
				"BoundarySpec JSON: unknown 'kind' = '" + kind + "'");
		}
	}

	return spec;
}

BoundarySpec parseBoundarySpecFromFile(const std::string& path)
{
	std::ifstream in(path);
	if (!in) {
		throw std::invalid_argument(
			"BoundarySpec JSON: cannot open '" + path + "'");
	}
	std::ostringstream ss;
	ss << in.rdbuf();
	return parseBoundarySpecFromJsonString(ss.str());
}
