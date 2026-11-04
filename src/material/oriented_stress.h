#pragma once

#include <optional>

#include "core/types.h"
#include "material/material_model.h"
#include "material/material_state.h"

// Frame-aware wrappers around the MaterialModel stress queries.
//
// When a Gauss point carries a local material-axis triad Q = [e1 | e2 | e3]
// (see MaterialOrientation), the constitutive law must be evaluated in that
// local frame and the result rotated back to global coordinates:
//
//     F_loc        = Q^T F Q
//     Pk2nd_loc    = material(F_loc, ...)
//     Pk2nd_global = Q Pk2nd_loc Q^T
//
// When Q is absent the call collapses to the plain global-frame evaluation
// with zero extra work. Keeping this in one place lets Quad4 / Hex8 share
// the exact same rotation logic on both the committing and the probe paths
// (the plane-stress F33 Newton iteration in Quad4 needs the probe variant).
//
// Q being orthogonal, Q^T F Q is a similarity transform of F and the inverse
// rotation Q (.) Q^T maps the symmetric Pk2nd tensor back. For an isotropic
// material the response commutes with any orthogonal Q, so the wrapped value
// equals the unwrapped one to round-off — which is exactly what makes
// "debug isotropic, then switch to anisotropic" seamless.

// Committing evaluation — advances history variables (dt forwarded).
inline Matrix3d computeStressPk2ndOriented(
	MaterialModel& material,
	const Matrix3d& F,
	MaterialState& state,
	double dt,
	const std::optional<Matrix3d>& Q)
{
	if (!Q) {
		return material.computeStressPk2nd(F, state, dt);
	}
	const Matrix3d& q = *Q;
	const Matrix3d Floc = q.transpose() * F * q;
	const Matrix3d Pk2ndLoc = material.computeStressPk2nd(Floc, state, dt);
	return q * Pk2ndLoc * q.transpose();
}

// Probe evaluation — read-only with respect to per-GP history.
inline Matrix3d computeStressPk2ndProbeOriented(
	MaterialModel& material,
	const Matrix3d& F,
	const MaterialState& state,
	const std::optional<Matrix3d>& Q)
{
	if (!Q) {
		return material.computeStressPk2ndProbe(F, state);
	}
	const Matrix3d& q = *Q;
	const Matrix3d Floc = q.transpose() * F * q;
	const Matrix3d Pk2ndLoc = material.computeStressPk2ndProbe(Floc, state);
	return q * Pk2ndLoc * q.transpose();
}
