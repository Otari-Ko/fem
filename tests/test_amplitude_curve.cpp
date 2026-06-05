// Unit tests for the four AmplitudeCurve concrete types.
//
// Each curve is checked at the boundary points and at one or two interior
// points. The tolerance is tight (1e-12) because everything reduces to a
// closed-form arithmetic expression.

#include <cmath>
#include <cstdio>
#include <cstdlib>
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

	if (!ok) {
		return EXIT_FAILURE;
	}
	std::printf("PASS: all four AmplitudeCurve types\n");
	return EXIT_SUCCESS;
}
