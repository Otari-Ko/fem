#pragma once

#include <memory>

#include "core/types.h"
#include "material/material_model.h"

// Compressible Neo-Hookean hyperelastic material in decoupled
// volumetric-isochoric form (Wriggers 3.118, Holzapfel Ch.6.4).
//
// Strain energy is split cleanly into a volumetric potential that sees only
// the Jacobian J = det(F) and an isochoric potential that sees only the
// unimodular part F_bar = J^{-1/3} F:
//
//   psi(F) = psi_vol(J) + psi_iso(F_bar).
//
// Isochoric part: standard Neo-Hookean expressed on the isochoric part of C
//
//   psi_iso = (mu/2) (I_1_bar - 3),         I_1_bar = J^{-2/3} tr(C).
//
// Volumetric part: Hartmann-Neff (2003), polyconvex, grows at both J -> 0
// and J -> infinity, correct infinitesimal bulk modulus k:
//
//   psi_vol(J) = (k/50) (J^5 + J^{-5} - 2).
//
// Derived stresses (Wriggers 3.104, 3.83):
//   Pk2nd_iso = mu J^{-2/3} ( I - (I_1/3) C^{-1} )
//   Pk2nd_vol = (k/10) ( J^5 - J^{-5} ) C^{-1}
//   Pk2nd     = Pk2nd_iso + Pk2nd_vol
//
// Cauchy form (for reference, T = (1/J) F Pk2nd F^T):
//   T_iso = (mu/J) dev(b_bar),   b_bar = J^{-2/3} F F^T
//   T_vol = (k/10) ( J^4 - J^{-6} ) I        (pure pressure).
//
// Infinitesimal limit (J -> 1) recovers linear isotropic elasticity with
// shear modulus mu and bulk modulus k.
class NeoHookean : public MaterialModel {
public:
	// Construct directly from the two physically orthogonal moduli:
	//   shearModulus   mu (Pa) — controls deviatoric (isochoric) response.
	//   bulkModulus    k  (Pa) — controls volumetric response; take it large
	//                            compared to mu for near-incompressibility.
	//
	// This input choice avoids the degeneracy of (E, nu) as nu -> 0.5
	// (where Lambda -> infinity but k stays finite) and makes the
	// near-incompressible regime a numerically well-conditioned limit
	// k/mu -> infinity. Density is held by the Mesh (not the material) — see
	// the comment in material_model.h.
	NeoHookean(double shearModulus, double bulkModulus);

	// Compute Pk2nd from F using the volumetric-isochoric split described
	// above. `state` and `dt` are unused (hyperelastic).
	Matrix3d computeStressPk2nd(
		const Matrix3d& F,
		MaterialState& state,
		double dt) override;

	// Hyperelastic — probe and commit are identical here (no history),
	// implemented as a thin delegate.
	Matrix3d computeStressPk2ndProbe(
		const Matrix3d& F,
		const MaterialState& state) override;

	// Factory for an empty Neo-Hookean state (hyperelastic).
	std::unique_ptr<MaterialState> createState() const override;

	// Shear modulus mu (Pa). Exposed for tests, stabilizer tuning, etc.
	double mu() const { return mu_; }

	// Bulk modulus k (Pa). Exposed for tests and analytical comparisons.
	double k() const { return k_; }

private:
	// Shear modulus (Pa).
	double mu_;

	// Bulk modulus (Pa).
	double k_;
};
