#include "material/neo_hookean.h"

#include <cmath>

namespace {

class NeoHookeanState : public MaterialState {
	// Hyperelastic: no history variables.
};

} // namespace

NeoHookean::NeoHookean(double youngModulus, double poissonRatio, double density)
	: lambda_(youngModulus * poissonRatio
		/ ((1.0 + poissonRatio) * (1.0 - 2.0 * poissonRatio))),
	  mu_(youngModulus / (2.0 * (1.0 + poissonRatio))),
	  rho_(density)
{
}

Matrix3d NeoHookean::computeStressPk1st(
	const Matrix3d& F,
	MaterialState& /*state*/) const
{
	// Right Cauchy-Green tensor: C = F^T F  (Wriggers 3.14).
	Matrix3d C = F.transpose() * F;
	Matrix3d Cinv = C.inverse();
	double J = F.determinant();

	// Pk2nd = mu (I - C^{-1}) + (Lambda/2)(J^2 - 1) C^{-1}
	Matrix3d Pk2nd = mu_ * (Matrix3d::Identity() - Cinv)
		+ 0.5 * lambda_ * (J * J - 1.0) * Cinv;

	// Pk1st = F * Pk2nd (Wriggers 3.83).
	return F * Pk2nd;
}

std::unique_ptr<MaterialState> NeoHookean::createState() const
{
	return std::make_unique<NeoHookeanState>();
}

double NeoHookean::waveSpeed() const
{
	// Dilatational (longitudinal) wave speed: c_L = sqrt((Lambda + 2 mu) / rho).
	return std::sqrt((lambda_ + 2.0 * mu_) / rho_);
}
