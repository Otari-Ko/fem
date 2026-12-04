#pragma once

#include <array>
#include <memory>

#include "core/tensors.h"
#include "material/material_model.h"

// Cubic elasticity [MPa], viscosity [s], dimensionless exponent and latent
// ratio, and hardening stresses [MPa]. All tensors use crystal axes.
struct CrystalPlasticityParams {
	double c11, c12, c44;
	double eta, p;
	double h0, tau0, taus;
	double q;
	bool preservePlasticVolume = false;
	bool useElasticSlipGeometry = false;
};

constexpr int kNumSlipSystems = 12;

// Fixed-size history at one Gauss point. Fp and A are dimensionless;
// g holds resistances [MPa], positive signs first, then negative signs.
// Use CrystalPlasticity::createState() to initialise g to tau0.
class CrystalPlasticityState : public MaterialState {
public:
	Matrix3d Fp = Matrix3d::Identity();
	std::array<double, 2 * kNumSlipSystems> g{};
	double A = 0.0;
	// Enabled per point only in monitored solves.
	int relaxationPoint = -1;
};

// Explicit FCC crystal plasticity with multiplicative F = Fe Fp.
// Orientation is supplied by fem's existing oriented-stress wrappers.
class CrystalPlasticity : public MaterialModel {
public:
	// Validate finite parameters and the documented material inequalities,
	// build cubic C6 in MARC order, and initialise the shared slip table.
	explicit CrystalPlasticity(const CrystalPlasticityParams& params);

	// Return Pk2nd [MPa] at F in crystal axes; advance Fp/g/A and odqvist
	// by dt [s]. Requires det(F) > 0 and a state made by createState().
	// Elastic slip geometry resolves the Mandel stress on the lattice dyads.
	// With volume preservation enabled, normalize the changed Euler trial
	// to det(Fp) = 1. Reject invalid trials before updating the history.
	// dt == 0 delegates to probe without writing any state bytes.
	Matrix3d computeStressPk2nd(
		const Matrix3d& F, MaterialState& state, double dt) override;

	// Elastic response at the stored Fp, in crystal axes, without slip
	// evolution or any modification of state (including output caches).
	Matrix3d computeStressPk2ndProbe(
		const Matrix3d& F, const MaterialState& state) override;

	// Fresh point: Fp = I, g = tau0, A = odqvist = 0.
	std::unique_ptr<MaterialState> createState() const override;

const CrystalPlasticityParams& parameters() const { return params_; }

private:
	CrystalPlasticityParams params_;
	Matrix6 C6_;
};
