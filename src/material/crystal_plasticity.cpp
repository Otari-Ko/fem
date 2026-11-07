#include "material/crystal_plasticity.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <format>
#include <stdexcept>
#include <utility>

#include <Eigen/Eigenvalues>

namespace {

constexpr std::array<std::array<int, 6>, kNumSlipSystems> kSlipSystems{{
	{ 0,  1, -1,  1, 1,  1},
	{-1,  0,  1,  1, 1,  1},
	{ 1, -1,  0,  1, 1,  1},
	{ 0,  1, -1, -1, 1,  1},
	{ 1,  0,  1, -1, 1,  1},
	{-1, -1,  0, -1, 1,  1},
	{ 0,  1,  1, -1, 1, -1},
	{ 1,  0, -1, -1, 1, -1},
	{-1, -1,  0, -1, 1, -1},
	{ 0,  1,  1,  1, 1, -1},
	{ 1, -1,  0,  1, 1, -1},
	{ 1,  0,  1,  1, 1, -1}
}};

static_assert([] {
	for (const auto& row : kSlipSystems) {
		int ss = 0, mm = 0, sm = 0;
		for (int i = 0; i < 3; ++i) {
			ss += row[i] * row[i];
			mm += row[i + 3] * row[i + 3];
			sm += row[i] * row[i + 3];
		}
		if (ss != 2 || mm != 3 || sm != 0) return false;
	}
	return true;
}(), "FCC slip directions must have |s|^2 = 2, |m|^2 = 3, s.m = 0");

// Shared unit-direction dyads in crystal axes; normalise once, not per step.
const std::array<Matrix3d, kNumSlipSystems>& slipDyads()
{
	static const auto dyads = [] {
		std::array<Matrix3d, kNumSlipSystems> result;
		for (int a = 0; a < kNumSlipSystems; ++a) {
			const auto& row = kSlipSystems[a];
			const Vector3d s(row[0], row[1], row[2]);
			const Vector3d m(row[3], row[4], row[5]);
			result[a] = s.normalized() * m.normalized().transpose();
		}
		return result;
	}();
	return dyads;
}

// Inverse square root of a symmetric positive-definite 3x3 tensor.
// Fixed-size Eigen eigensolver; no history changes or dynamic matrices.
Matrix3d inverseSqrtSym(const Matrix3d& M)
{
	const Eigen::SelfAdjointEigenSolver<Matrix3d> solver(M);
	assert(solver.info() == Eigen::Success);
	assert(solver.eigenvalues().minCoeff() > 0.0);
	return solver.eigenvectors()
		* solver.eigenvalues().array().sqrt().inverse().matrix().asDiagonal()
		* solver.eigenvectors().transpose();
}

// Cubic elastic Pk2nd on the intermediate configuration, in crystal axes.
Matrix3d elasticPk2ndIntermediate(const Matrix3d& Fe, const Matrix6& C6)
{
	const Matrix3d Ee = 0.5 * (Fe.transpose() * Fe - Matrix3d::Identity());
	return derToMatrix(Ee, C6);
}

} // namespace

CrystalPlasticity::CrystalPlasticity(const CrystalPlasticityParams& params)
	: params_(params), C6_(Matrix6::Zero())
{
	for (const auto& [name, value] : {
		std::pair{"c11", params.c11}, {"c12", params.c12}, {"c44", params.c44},
		{"eta", params.eta}, {"p", params.p}, {"h0", params.h0},
		{"tau0", params.tau0}, {"taus", params.taus}, {"q", params.q}}) {
		if (!std::isfinite(value)) {
			throw std::invalid_argument(std::format(
				"CrystalPlasticity: {} must be finite", name));
		}
	}
	if (!(params.c11 > params.c12))
		throw std::invalid_argument("CrystalPlasticity: c11 must be greater than c12");
	if (!(params.c44 > 0.0))
		throw std::invalid_argument("CrystalPlasticity: c44 must be positive");
	if (!(params.eta > 0.0))
		throw std::invalid_argument("CrystalPlasticity: eta must be positive");
	if (!(params.p > 0.0))
		throw std::invalid_argument("CrystalPlasticity: p must be positive");
	if (!(params.h0 >= 0.0))
		throw std::invalid_argument("CrystalPlasticity: h0 must be non-negative");
	if (!(params.tau0 > 0.0))
		throw std::invalid_argument("CrystalPlasticity: tau0 must be positive");
	if (!(params.taus > params.tau0))
		throw std::invalid_argument("CrystalPlasticity: taus must be greater than tau0");

	C6_.block<3, 3>(0, 0).setConstant(params.c12);
	C6_.diagonal().head<3>().setConstant(params.c11);
	C6_.diagonal().tail<3>().setConstant(params.c44);
	slipDyads();
}

Matrix3d CrystalPlasticity::computeStressPk2nd(
	const Matrix3d& F, MaterialState& state, double dt)
{
	assert(std::isfinite(dt) && dt >= 0.0);
	if (dt == 0.0) return computeStressPk2ndProbe(F, state);
	assert(F.allFinite() && F.determinant() > 0.0);
	auto& st = static_cast<CrystalPlasticityState&>(state);
	const Matrix3d Fe = F * st.Fp.inverse();
	const Matrix3d slipStress = params_.useElasticSlipGeometry
		? Matrix3d((Fe.transpose() * Fe) * elasticPk2ndIntermediate(Fe, C6_))
		: Matrix3d(Fe * elasticPk2ndIntermediate(Fe, C6_) * Fe.transpose());
	const Matrix3d Re = params_.useElasticSlipGeometry
		? Matrix3d(Matrix3d::Identity())
		: Matrix3d(Fe * inverseSqrtSym(Fe.transpose() * Fe));
	const auto& dyads = slipDyads();
	std::array<double, 2 * kNumSlipSystems> lambda;
	Matrix3d Lp = Matrix3d::Zero();
	double A = st.A;
	for (int direction = 0; direction < 2; ++direction) {
		const double sign = direction == 0 ? 1.0 : -1.0;
		for (int a = 0; a < kNumSlipSystems; ++a) {
			const int alpha = direction * kNumSlipSystems + a;
			double resolved;
			if (params_.useElasticSlipGeometry) {
				resolved = sign * (slipStress.array() * dyads[a].array()).sum();
			} else {
				// shortcut: the Fortran projection accounts for lattice rotation only.
				const Matrix3d rotated = Re * dyads[a] * Re.transpose();
				const Matrix3d P = (0.5 * sign) * (rotated + rotated.transpose());
				resolved = (slipStress.array() * P.array()).sum();
			}
			const double phi = std::max(0.0, resolved - st.g[alpha]);
			lambda[alpha] = (std::pow(phi / st.g[alpha] + 1.0, params_.p) - 1.0) / params_.eta;
			Lp += (sign * lambda[alpha]) * dyads[a];
			A += dt * lambda[alpha];
		}
	}
	// shortcut: the default Euler step drifts det(Fp), as in the Fortran law.
	Matrix3d Fp = st.Fp;
	Fp += (dt * Lp * st.Fp).eval();
	if (params_.preservePlasticVolume && Fp != st.Fp) {
		const double detFp = Fp.determinant();
		if (!std::isfinite(detFp) || detFp <= 0.0) {
			throw std::domain_error(
				"CrystalPlasticity: preserve_plastic_volume requires a finite positive trial det(Fp)");
		}
		Fp = unimodular(Fp);
		if (!Fp.allFinite()) {
			throw std::domain_error("CrystalPlasticity: preserve_plastic_volume produced non-finite Fp");
		}
	}
	st.Fp = Fp;
	st.A = A;
	const double sech = 1.0 / std::cosh(params_.h0 * st.A / (params_.taus - params_.tau0));
	const double h = params_.h0 * sech * sech;
	for (int alpha = 0; alpha < static_cast<int>(lambda.size()); ++alpha) {
		for (int beta = 0; beta < static_cast<int>(lambda.size()); ++beta) {
			const bool same = alpha % kNumSlipSystems == beta % kNumSlipSystems;
			st.g[alpha] += dt * h * (params_.q + (1.0 - params_.q) * same) * lambda[beta];
		}
	}
	st.odqvist = st.A;
	return computeStressPk2ndProbe(F, state);
}

Matrix3d CrystalPlasticity::computeStressPk2ndProbe(
	const Matrix3d& F, const MaterialState& state)
{
	assert(F.allFinite() && F.determinant() > 0.0);
	const auto& st = static_cast<const CrystalPlasticityState&>(state);
	const Matrix3d invFp = st.Fp.inverse();
	return invFp * elasticPk2ndIntermediate(F * invFp, C6_) * invFp.transpose();
}

std::unique_ptr<MaterialState> CrystalPlasticity::createState() const
{
	auto state = std::make_unique<CrystalPlasticityState>();
	state->g.fill(params_.tau0);
	return state;
}
