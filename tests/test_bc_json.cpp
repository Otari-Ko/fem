// Tests for the JSON -> BoundarySpec parser. Exercises every BC kind
// (dirichlet / pressure / nodalForce) and every amplitude type, plus
// representative error cases.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>

#include "bc/boundary_spec.h"
#include "io/bc_json.h"

namespace {

bool nearEq(double a, double b, double tol = 1.0e-12)
{
	return std::abs(a - b) <= tol * (1.0 + std::abs(b));
}

bool happyPath()
{
	const std::string text = R"({
		"amplitudes": {
			"pull":     { "type": "ramp", "t0": 0, "t1": 1e-3, "v0": 0, "v1": 1 },
			"hold":     { "type": "constant", "value": 1 },
			"trapezoid":{ "type": "table",
			              "points": [[0,0],[1e-3,1],[2e-3,1],[3e-3,0]] },
			"vibrate":  { "type": "sine",
			              "omega": 6283.18530717958, "phase": 0, "amp": 0.5 }
		},
		"boundary": [
			{ "kind": "dirichlet", "group": "left",
			  "fix": ["x"], "value": 0 },
			{ "kind": "dirichlet", "group": "right",
			  "fix": ["x"], "value": 0.01, "amplitude": "pull" },
			{ "kind": "dirichlet", "group": "topBottom",
			  "fix": ["y"], "value": [0, 0, 0] },
			{ "kind": "pressure", "group": "innerSurface",
			  "value": 1.0e6, "amplitude": "pull" },
			{ "kind": "nodalForce", "group": "tipNode",
			  "value": [0, -1000, 0], "amplitude": "hold" }
		]
	})";

	BoundarySpec spec = parseBoundarySpecFromJsonString(text);

	if (spec.amplitudes.size() != 4) {
		std::printf("FAIL: expected 4 amplitudes, got %zu\n", spec.amplitudes.size());
		return false;
	}
	if (spec.dirichlet.size() != 3) {
		std::printf("FAIL: expected 3 dirichlet entries, got %zu\n", spec.dirichlet.size());
		return false;
	}
	if (spec.pressure.size() != 1 || spec.nodalForce.size() != 1) {
		std::printf("FAIL: pressure/nodalForce counts wrong\n");
		return false;
	}

	// Amplitude lookup.
	const AmplitudeCurve* pull = spec.findAmplitude("pull");
	if (pull == nullptr) {
		std::printf("FAIL: 'pull' amplitude missing\n");
		return false;
	}
	if (!nearEq(pull->evaluate(0.5e-3), 0.5)) {
		std::printf("FAIL: 'pull' midpoint expected 0.5, got %g\n", pull->evaluate(0.5e-3));
		return false;
	}

	const AmplitudeCurve* hold = spec.findAmplitude("hold");
	if (hold == nullptr || !nearEq(hold->evaluate(99.0), 1.0)) {
		std::printf("FAIL: 'hold' constant\n");
		return false;
	}

	const AmplitudeCurve* trap = spec.findAmplitude("trapezoid");
	if (trap == nullptr || !nearEq(trap->evaluate(1.5e-3), 1.0)) {
		std::printf("FAIL: 'trapezoid' plateau\n");
		return false;
	}

	const AmplitudeCurve* vib = spec.findAmplitude("vibrate");
	if (vib == nullptr || !nearEq(vib->evaluate(0.0), 0.0, 1.0e-10)) {
		std::printf("FAIL: 'vibrate' at t=0\n");
		return false;
	}

	// Empty-name amplitude lookup returns nullptr.
	if (spec.findAmplitude("") != nullptr) {
		std::printf("FAIL: empty name should return nullptr\n");
		return false;
	}

	// Dirichlet semantics.
	const auto& dRight = spec.dirichlet[1];
	if (dRight.groupName != "right" || !dRight.fixed[0] || dRight.fixed[1]
		|| !nearEq(dRight.baseValue[0], 0.01) || dRight.amplitudeName != "pull") {
		std::printf("FAIL: 'right' Dirichlet wrong\n");
		return false;
	}

	// Pressure kept verbatim.
	if (spec.pressure[0].groupName != "innerSurface"
		|| !nearEq(spec.pressure[0].baseValue, 1.0e6)
		|| spec.pressure[0].amplitudeName != "pull") {
		std::printf("FAIL: pressure entry wrong\n");
		return false;
	}

	// Nodal force vector preserved.
	const auto& f = spec.nodalForce[0];
	if (f.groupName != "tipNode"
		|| !nearEq(f.baseValue[1], -1000.0)
		|| !nearEq(f.baseValue[0], 0.0) || !nearEq(f.baseValue[2], 0.0)) {
		std::printf("FAIL: nodalForce entry wrong\n");
		return false;
	}

	return true;
}

bool checkCosinePeriodJson()
{
	const auto spec = parseBoundarySpecFromJsonString(R"({
		"amplitudes":{"smooth":{"type":"one_minus_cos","T":0.04}}, "boundary":[]
	})");
	const auto* curve = spec.findAmplitude("smooth");
	if (!curve || !nearEq(curve->evaluate(0.02), 2.0)) return false;
	for (const std::string fields : {"", R"(,"T":true)", R"(,"T":"1")", R"(,"T":0)", R"(,"T":-1)"}) {
		try {
			(void)parseBoundarySpecFromJsonString(
				R"({"amplitudes":{"smooth":{"type":"one_minus_cos")" + fields + R"(}},"boundary":[]})");
			return false;
		} catch (const std::invalid_argument&) {}
	}
	return true;
}

bool unknownAmplitudeThrows()
{
	const std::string text = R"({
		"boundary": [
			{ "kind": "dirichlet", "group": "left", "fix": ["x"],
			  "value": 1, "amplitude": "doesNotExist" }
		]
	})";
	BoundarySpec spec = parseBoundarySpecFromJsonString(text);
	try {
		(void)spec.findAmplitude("doesNotExist");
	} catch (const std::out_of_range&) {
		return true;
	}
	std::printf("FAIL: lookup of unknown amplitude should throw\n");
	return false;
}

bool sumUsesNamedCurvesAtTheSameTime()
{
	const auto spec = parseBoundarySpecFromJsonString(R"({
		"amplitudes": {
			"combined": {"type":"sum","curves":["ramp","subsum"]},
			"subsum": {"type":"sum","curves":["sin","offset"]},
			"sin": {"type":"sine","omega":6.283185307179586,"phase":0,"amp":2},
			"offset": {"type":"constant","value":-1},
			"ramp": {"type":"ramp","t0":0,"t1":1,"v0":0,"v1":1}
		}, "boundary": [{"kind":"pressure","group":"top","value":3,"amplitude":"combined"}]
	})");
	const auto* sum = spec.findAmplitude(spec.pressure.at(0).amplitudeName);
	if (nearEq(sum->evaluate(0.0), -1.0) && nearEq(sum->evaluate(0.25), 1.25)
		&& nearEq(sum->evaluate(0.75), -2.25) && nearEq(sum->evaluate(1.0), 0.0)) {
		return true;
	}
	std::printf("FAIL: nested amplitude sum must use pointwise curve values\n");
	return false;
}

bool invalidSumsThrow()
{
	for (const std::string terms : {R"(["offset"])", R"(["offset","offset"])",
		R"(["offset","missing"])", R"(["offset","other"])"}) {
		const std::string text = R"({"boundary":[],"amplitudes":{
			"combined":{"type":"sum","curves":)" + terms + R"(},
			"other":{"type":"sum","curves":["combined","offset"]},
			"offset":{"type":"constant","value":1}
		}})";
		try {
			(void)parseBoundarySpecFromJsonString(text);
		} catch (const std::invalid_argument&) {
			continue;
		}
		std::printf("FAIL: invalid amplitude sum for %s\n", terms.c_str());
		return false;
	}
	return true;
}

bool unknownKindThrows()
{
	const std::string text = R"({
		"boundary": [
			{ "kind": "magic", "group": "left", "value": 0 }
		]
	})";
	try {
		(void)parseBoundarySpecFromJsonString(text);
	} catch (const std::invalid_argument&) {
		return true;
	}
	std::printf("FAIL: unknown 'kind' should throw\n");
	return false;
}

bool missingBoundaryThrows()
{
	try {
		(void)parseBoundarySpecFromJsonString(R"({"amplitudes": {}})");
	} catch (const std::invalid_argument&) {
		return true;
	}
	std::printf("FAIL: missing 'boundary' array should throw\n");
	return false;
}

} // namespace

int main()
{
	bool ok = true;
	ok &= happyPath();
	ok &= checkCosinePeriodJson();
	ok &= unknownAmplitudeThrows();
	ok &= sumUsesNamedCurvesAtTheSameTime();
	ok &= invalidSumsThrow();
	ok &= unknownKindThrows();
	ok &= missingBoundaryThrows();
	if (!ok) {
		return EXIT_FAILURE;
	}
	std::printf("PASS: BC JSON parser\n");
	return EXIT_SUCCESS;
}
