#pragma once

#include <memory>

#include "core/types.h"
#include "material/material_model.h"

// Compressible Neo-Hookean hyperelastic material.
//
// Strain energy density (compressible form consistent with Wriggers
// (3.116)-(3.120), p.44-46):
//   psi = (mu/2)(I_C - 3) + (Lambda/4)(J^2 - 1) - (mu + Lambda/2) ln(J)
//
// Cauchy stress — Wriggers (3.120):
//   T = Lambda/(2 J) (J^2 - 1) I + mu/J (b - I)
//
// 2nd Piola-Kirchhoff (derived from T via Pk2nd = J F^{-1} T F^{-T}):
//   Pk2nd = mu (I - C^{-1}) + (Lambda/2)(J^2 - 1) C^{-1}
//
// In the infinitesimal-strain limit this reduces to linear isotropic
// elasticity with Lame parameters Lambda and mu.
class NeoHookean : public MaterialModel {
public:
	// Construct from engineering parameters.
	//   youngModulus  — Young's modulus E (Pa).
	//   poissonRatio  — Poisson's ratio nu (-).
	//   density       — reference mass density rho_0 (kg/m^3).
	// Lame parameters Lambda and mu are derived internally from (E, nu).
	NeoHookean(double youngModulus, double poissonRatio, double density);

	// Compute Pk1st from F. Implements the formula described in the class
	// comment. `state` is unused (hyperelastic).
	Matrix3d computeStressPk1st(
		const Matrix3d& F,
		MaterialState& state) const override;

	// Factory for a fresh Neo-Hookean state (an empty history container).
	std::unique_ptr<MaterialState> createState() const override;

	// Reference mass density (kg/m^3).
	double density() const override { return rho_; }

	// Dilatational wave speed c_L = sqrt((Lambda + 2 mu) / rho).
	double waveSpeed() const override;

	// First Lame parameter Lambda. Exposed for tests / verification.
	double lambda() const { return lambda_; }

	// Shear modulus (second Lame parameter) mu. Exposed for tests / verification.
	double mu() const { return mu_; }

private:
	// First Lame parameter (Pa). Derived from (E, nu) at construction.
	double lambda_;

	// Shear modulus / second Lame parameter (Pa). Derived from (E, nu).
	double mu_;

	// Reference mass density rho_0 (kg/m^3).
	double rho_;
};
