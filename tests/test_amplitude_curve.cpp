// Unit tests for the built-in amplitude curves.
//
// Each curve is checked at the boundary points and at one or two interior
// points. The tolerance is tight (1e-12) because everything reduces to a
// closed-form arithmetic expression.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "bc/amplitude_curve.h"

namespace {

constexpr double kTol = 1.0e-12;

bool nearEq(double a, double b, double tol = kTol)
{
	return std::abs(a - b) <= tol * (1.0 + std::abs(b));
}

bool checkConstant()
{
	ConstantAmplitude c(2.5);
	if (!nearEq(c.evaluate(-1.0), 2.5)) return false;
	if (!nearEq(c.evaluate(0.0), 2.5)) return false;
	if (!nearEq(c.evaluate(1.0e6), 2.5)) return false;
	return true;
}

bool checkRamp()
{
	// Ramp from 0 at t=0 to 1 at t=1 ms; held flat outside.
	RampAmplitude r(0.0, 1.0e-3, 0.0, 1.0);
	if (!nearEq(r.evaluate(-0.5e-3), 0.0)) return false;
	if (!nearEq(r.evaluate(0.0), 0.0)) return false;
	if (!nearEq(r.evaluate(0.25e-3), 0.25)) return false;
	if (!nearEq(r.evaluate(0.5e-3), 0.5)) return false;
	if (!nearEq(r.evaluate(1.0e-3), 1.0)) return false;
	if (!nearEq(r.evaluate(2.0e-3), 1.0)) return false;
	return true;
}

bool checkTable()
{
	// Three-point table: (0,0), (1,2), (2,0). Triangle peak at t=1.
	TableAmplitude tab({{0.0, 0.0}, {1.0, 2.0}, {2.0, 0.0}});
	if (!nearEq(tab.evaluate(-1.0), 0.0)) return false;
	if (!nearEq(tab.evaluate(0.0), 0.0)) return false;
	if (!nearEq(tab.evaluate(0.5), 1.0)) return false;
	if (!nearEq(tab.evaluate(1.0), 2.0)) return false;
	if (!nearEq(tab.evaluate(1.5), 1.0)) return false;
	if (!nearEq(tab.evaluate(2.0), 0.0)) return false;
	if (!nearEq(tab.evaluate(3.0), 0.0)) return false;
	return true;
}

bool checkSine()
{
	// 1 kHz sine, unit amplitude, zero phase.
	const double omega = 2.0 * 3.14159265358979323846 * 1000.0;
	SineAmplitude s(omega, 0.0, 1.0);

	if (!nearEq(s.evaluate(0.0), 0.0)) return false;

	const double tQuarter = 0.25 / 1000.0;          // 1/4 period.
	if (!nearEq(s.evaluate(tQuarter), 1.0, 1.0e-10)) return false;

	const double tHalf = 0.5 / 1000.0;
	if (!nearEq(s.evaluate(tHalf), 0.0, 1.0e-10)) return false;

	return true;
}

bool checkOneMinusCos()
{
	const double T = 0.004;
	const OneMinusCosAmplitude curve(T);
	constexpr double expected[] = {0.0, 1.0, 2.0, 1.0};
	for (int i = 0; i <= 8; ++i) {
		if (!nearEq(curve.evaluate(i * T / 4.0), expected[i % 4])) return false;
	}
	// Quadratic start: halving a small time reduces the amplitude fourfold.
	const double small = curve.evaluate(T * 1e-9);
	if (!(small > 0.0) || !nearEq(curve.evaluate(T * 2e-9) / small, 4.0)) return false;
	for (double bad : {0.0, -T, std::numeric_limits<double>::infinity(),
	                   std::numeric_limits<double>::quiet_NaN()}) {
		try {
			(void)OneMinusCosAmplitude(bad);
			return false;
		} catch (const std::invalid_argument&) {}
	}
	return true;
}

bool checkUser()
{
	// Sinusoidal pressure with (1 - cos) ramp-in envelope. Mirrors
	// FEM_projects/aorta_failure_axisym/sin_pressure_loading.py.
	const double pMax = 0.0293309;
	const double pMin = 0.0199984;
	const double T = 1.5;
	const double tRamp = 1.5;
	UserAmplitude u({{"p_max", pMax}, {"p_min", pMin}, {"T", T}, {"t_ramp", tRamp}});

	const double pi = 3.14159265358979323846;
	const double mean = 0.5 * (pMax + pMin);
	const double amp = 0.5 * (pMax - pMin);

	auto ref = [&](double t) {
		const double w = (t < tRamp) ? 0.5 * (1.0 - std::cos(pi * t / tRamp)) : 1.0;
		return w * (mean + amp * std::sin(2.0 * pi * t / T));
	};

	// At t = 0 the envelope is exactly zero -> no load step.
	if (!nearEq(u.evaluate(0.0), 0.0)) return false;
	// Inside the ramp and well past it.
	if (!nearEq(u.evaluate(0.37), ref(0.37))) return false;
	if (!nearEq(u.evaluate(tRamp), ref(tRamp))) return false;
	if (!nearEq(u.evaluate(5.0), ref(5.0))) return false;
	// Past the ramp the envelope is unity, so peak equals mean + amp = p_max.
	if (!nearEq(u.evaluate(tRamp + 0.25 * T), pMax, 1.0e-10)) return false;
	return true;
}

} // namespace

int main()
{
	bool ok = true;

	if (!checkConstant()) {
		std::printf("FAIL: ConstantAmplitude\n");
		ok = false;
	}
	if (!checkRamp()) {
		std::printf("FAIL: RampAmplitude\n");
		ok = false;
	}
	if (!checkTable()) {
		std::printf("FAIL: TableAmplitude\n");
		ok = false;
	}
	if (!checkSine()) {
		std::printf("FAIL: SineAmplitude\n");
		ok = false;
	}
	if (!checkUser()) {
		std::printf("FAIL: UserAmplitude\n");
		ok = false;
	}
	if (!checkOneMinusCos()) {
		std::printf("FAIL: OneMinusCosAmplitude\n");
		ok = false;
	}

	if (!ok) {
		return EXIT_FAILURE;
	}
	std::printf("PASS: amplitude curves\n");
	return EXIT_SUCCESS;
}
