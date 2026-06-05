#include "material/neo_hookean.h"

#include <cmath>

namespace {

class NeoHookeanState : public MaterialState {
	// Hyperelastic: no history variables.
};

} // namespace

NeoHookean::NeoHookean(double shearModulus, double bulkModulus)
	: mu_(shearModulus), k_(bulkModulus)
{
}

Matrix3d NeoHookean::computeStressPk2nd(
	const Matrix3d& F,
	MaterialState& /*state*/,
	double /*dt*/)
{
	// Kinematic invariants used below (Wriggers 3.14, 3.16, 3.6).
	Matrix3d C    = F.transpose() * F;
	Matrix3d Cinv = C.inverse();
	double I1 = C.trace();
	double J  = F.determinant();

	// Volumetric-isochoric split:
	//   Pk2nd_iso = mu J^{-2/3} ( I - (I_1/3) C^{-1} )
	//   Pk2nd_vol = (k/10) ( J^5 - J^{-5} ) C^{-1}
	// The isochoric part is the pull-back of J^{-2/3} dev(b_bar); the
	// volumetric part is the derivative of Hartmann-Neff psi_vol.
	double Jm23 = std::pow(J, -2.0 / 3.0);
	Matrix3d Pk2ndIso =
		mu_ * Jm23 * (Matrix3d::Identity() - (I1 / 3.0) * Cinv);

	double J5   = std::pow(J,  5.0);
	double Jm5  = std::pow(J, -5.0);
	Matrix3d Pk2ndVol = (k_ / 10.0) * (J5 - Jm5) * Cinv;

	return Pk2ndIso + Pk2ndVol;
}

Matrix3d NeoHookean::computeStressPk2ndProbe(
	const Matrix3d& F,
	const MaterialState& /*state*/)
{
	// Hyperelastic — no history to skip. Delegate to the commit version
	// with a throwaway state; const_cast is safe because the commit method
	// only writes to MaterialState for history-dependent laws (this class
	// has none).
	MaterialState dummy;
	return computeStressPk2nd(F, dummy, 0.0);
}

std::unique_ptr<MaterialState> NeoHookean::createState() const
{
	return std::make_unique<NeoHookeanState>();
}
