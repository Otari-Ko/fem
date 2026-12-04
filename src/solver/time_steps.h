#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

// Count full fixed steps. A quotient one representable double above a positive
// integer can result from converting decimal times and dividing (1e-5 / 1e-6).
inline int fixedStepCount(double tEnd, double dt)
{
	if (!std::isfinite(dt) || dt <= 0.0 || !std::isfinite(tEnd) || tEnd < 0.0)
		throw std::invalid_argument("Expected a finite positive dt and a finite nonnegative t_end");
	if (tEnd == 0.0) return 0;

	const double ratio = tEnd / dt;
	const double steps = std::max(1.0, std::ceil(std::nextafter(ratio, 0.0)));
	// The integration loop also needs to represent the index after its last step.
	if (steps >= std::numeric_limits<int>::max())
		throw std::invalid_argument("Time step count exceeds the solver limit");
	return static_cast<int>(steps);
}
