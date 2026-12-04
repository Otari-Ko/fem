#include "io/loading_check.h"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <set>

namespace {
struct Start {
	double slope = 0, rise = std::numeric_limits<double>::infinity();
	bool delayedCorner = false;
};

Start characterize(const nlohmann::json& curves, const std::string& name, double end)
{
	if (name.empty()) return {};
	const auto& law = curves.at(name);
	const std::string type = law.at("type");
	if (type == "one_minus_cos") return {0, law.at("T").get<double>()/2};
	if (type == "sine") {
		const double w = law.at("omega"), a = law.at("amp"), phase = law.at("phase");
		if (w == 0 || a == 0) return {};
		return {a*w*std::cos(phase), std::numbers::pi/(2*std::abs(w))};
	}
	if (type == "sum") {
		Start result;
		for (const auto& child : law.at("curves")) {
			auto part = characterize(curves,child,end);
			result.slope += part.slope;
			result.rise = std::min(result.rise,part.rise);
			result.delayedCorner |= part.delayedCorner;
		}
		return result;
	}
	if (type == "user") {
		const auto& p = law.at("params");
		const double r = p.at("t_ramp"), T = p.at("T"), hi = p.at("p_max"), lo = p.at("p_min");
		if (hi == lo) return r > 0 && hi != 0 ? Start{0, r} : Start{};
		return {r > 0 ? 0 : (hi-lo)*std::numbers::pi/T, std::min(r > 0 ? r : T, T/4)};
	}
	std::vector<std::pair<double,double>> points;
	if (type == "table") points = law.at("points").get<decltype(points)>();
	if (type == "ramp") points = {{law.at("t0"),law.at("v0")},{law.at("t1"),law.at("v1")}};
	Start result;
	for (size_t i = 1; i < points.size(); ++i) {
		const auto [a, u] = points[i-1];
		const auto [b, v] = points[i];
		if (b <= 0 || a >= end || u == v) continue;
		if (a <= 0) result.slope = (v-u)/(b-a);
		if (std::isinf(result.rise) && a > 0 && u == 0) result.delayedCorner = true;
		result.rise = std::min(result.rise,b-a);
	}
	return result;
}
}

std::optional<double> checkLoadingHistory(const RunConfig& cfg, const BoundarySpec& spec)
{
	const auto& checks = cfg.stability;
	if (!checks.enabled || (!checks.smoothStart && !checks.quasistatic)) return {};
	std::set<std::string> active;
	for (const auto& d : spec.dirichlet)
		for (int k = 0; k < 3; ++k)
			if (d.fixed[k] && d.baseValue[k] != 0) active.insert(d.amplitudeName);
	for (const auto& p : spec.pressure) if (p.baseValue != 0) active.insert(p.amplitudeName);
	if (spec.periodic && !spec.periodic->H.isZero(0)) active.insert(spec.periodic->amplitudeName);
	// Also recognize concentrated forces in builds that support that load type.
	for (const auto& row : cfg.boundarySection.at("boundary")) {
		if (row.at("kind") != "nodalForce") continue;
		const auto& v = row.at("value");
		if (std::any_of(v.begin(),v.end(),[](const auto& x){return x.template get<double>() != 0;}))
			active.insert(row.value("amplitude",std::string{}));
	}
	double rise = std::numeric_limits<double>::infinity();
	const auto curves = cfg.boundarySection.value("amplitudes",nlohmann::json::object());
	for (const auto& name : active) {
		const auto* curve = spec.findAmplitude(name);
		const double initial = curve ? curve->evaluate(0) : 1;
		const auto start = characterize(curves,name,cfg.time.tEnd);
		if (checks.smoothStart && (initial != 0 || start.slope != 0 || start.delayedCorner))
			throw std::domain_error(std::format("STABILITY STOP step=0 t=0 SMOOTH_START amplitude='{}' initial={} initial_slope={} delayed_start_corner={}",name,initial,start.slope,start.delayedCorner));
		// A user duration describes composite or tabulated histories. It cannot
		// lengthen the known rise of a simple loading law or remove a step.
		const bool composite = !name.empty() && (curves.at(name).at("type") == "sum"
			|| curves.at(name).at("type") == "table" || curves.at(name).at("type") == "user");
		const double duration = composite && checks.riseTime ? *checks.riseTime : start.rise;
		if (initial != 0) rise = 0;
		rise = std::min(rise,duration);
	}
	if (active.empty() || (std::isinf(rise) && !checks.riseTime)) return {};
	return std::min({cfg.time.tEnd, rise, checks.riseTime.value_or(rise)});
}
