#pragma once

#include <cassert>
#include <cmath>

#include "material/oriented_stress.h"

inline void solvePlaneStressStretch(
	MaterialModel& material,
	Matrix3d& F,
	const MaterialState& state,
	const std::optional<Matrix3d>& Q) {
	// Solve Pk2nd_33(F) = 0 for F_33 by Newton iteration.
	// Central finite difference for the derivative. All inner
	// material calls go through computeStressPk2ndProbe so per-GP
	// history is type-safely not advanced — true even for damage
	// laws that depend on max-history strain (where the dt=0
	// trick from the old code path was insufficient).
	constexpr int maxIter = 30;
	constexpr double resTol = 1e-10;
	constexpr double h = 1e-6;
	double F33 = 1.0;
	for (int it = 0; it < maxIter; ++it) {
		F(2, 2) = F33;
		// The traction-free condition is on the GLOBAL Pk2nd_33, so
		// the probe stress is rotated back to global before reading
		// (2,2) (no-op when Q is empty).
		Matrix3d Pk2nd = computeStressPk2ndProbeOriented(
			material, F, state, Q);
		double res = Pk2nd(2, 2);
		if (std::abs(res) < resTol) break;
		F(2, 2) = F33 + h;
		double rPlus = computeStressPk2ndProbeOriented(
			material, F, state, Q)(2, 2);
		F(2, 2) = F33 - h;
		double rMinus = computeStressPk2ndProbeOriented(
			material, F, state, Q)(2, 2);
		double deriv = (rPlus - rMinus) / (2.0 * h);
		assert(std::abs(deriv) > 1e-30
			&& "PlaneStress Newton: zero derivative");
		F33 -= res / deriv;
	}
	F(2, 2) = F33;
}
