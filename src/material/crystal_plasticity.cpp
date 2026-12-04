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
	if (!(params.q >= 0.0))
		throw std::invalid_argument("CrystalPlasticity: q must be non-negative");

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

	// Resolved shear of system a is s_a . T . m_a with crystal-axis s, m:
	// Fortran law T = Re^T tau Re (tau = Fe Se Fe^T), elastic geometry T = Ce Se.
	const Matrix3d Fe = F * st.Fp.inverse();
	const Matrix3d Ce = Fe.transpose() * Fe;
	const Matrix3d Se = elasticPk2ndIntermediate(Fe, C6_);
	Matrix3d T;
	if (params_.useElasticSlipGeometry) {
		T = Ce * Se;
	} else {
		// shortcut: the Fortran projection accounts for lattice rotation only.
		const Matrix3d Re = Fe * inverseSqrtSym(Ce);
		T = Re.transpose() * (Fe * Se * Fe.transpose()) * Re;
	}
	const auto& dyads = slipDyads();
	std::array<double, kNumSlipSystems> resolved;
	for (int a = 0; a < kNumSlipSystems; ++a) {
		resolved[a] = (T.array() * dyads[a].array()).sum();
	}

	// Slip rates in Fortran order: all systems with sign +1, then with -1.
	std::array<double, 2 * kNumSlipSystems> rate;
	Matrix3d Lp = Matrix3d::Zero();
	double totalRate = 0.0;
	double inverseRelaxation = 0.0;
	for (int direction = 0; direction < 2; ++direction) {
		const double sign = direction == 0 ? 1.0 : -1.0;
		for (int a = 0; a < kNumSlipSystems; ++a) {
			const int alpha = direction * kNumSlipSystems + a;
			const double phi = std::max(0.0, sign * resolved[a] - st.g[alpha]);
			rate[alpha] = (std::pow(phi / st.g[alpha] + 1.0, params_.p) - 1.0) / params_.eta;
			if (st.relaxationPoint >= 0 && phi > 0.0) {
				// Local small-strain slip-rate tangent, summed over active systems.
				const double ratio = 1.0 + phi / st.g[alpha];
				const double slope = params_.p * std::pow(ratio, params_.p - 1.0)
					/ (params_.eta * st.g[alpha]);
				const double shear = std::max(params_.c44, 0.5 * (params_.c11 - params_.c12));
				inverseRelaxation += slope * (shear + ratio * params_.h0 * std::max(1.0, params_.q));
			}
			Lp += (sign * rate[alpha]) * dyads[a];
			totalRate += rate[alpha];
		}
	}
	if (st.relaxationPoint >= 0 && (!std::isfinite(totalRate) || !std::isfinite(inverseRelaxation)
		|| dt * inverseRelaxation > 1.0)) {
		throw std::domain_error(std::format("RELAXATION point={} dt={} relaxation_time={}", st.relaxationPoint, dt, 1.0 / inverseRelaxation));
	}
	if (totalRate == 0.0) {
		return computeStressPk2ndProbe(F, state);
	}

	// shortcut: the default Euler step drifts det(Fp), as in the Fortran law.
	Matrix3d Fp = st.Fp + dt * Lp * st.Fp;
	if (st.relaxationPoint >= 0 && (!Fp.allFinite() || !(Fp.determinant() > 0.0))) {
		throw std::domain_error("RELAXATION invalid trial plastic deformation gradient");
	}
	if (params_.preservePlasticVolume) {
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
	st.A += dt * totalRate;

	// Latent hardening: q for every other system, 1 for both signs of the same one.
	const double sech = 1.0 / std::cosh(params_.h0 * st.A / (params_.taus - params_.tau0));
	const double h = params_.h0 * sech * sech;
	for (int alpha = 0; alpha < 2 * kNumSlipSystems; ++alpha) {
		const int a = alpha % kNumSlipSystems;
		const double sameSystem = rate[a] + rate[a + kNumSlipSystems];
		st.g[alpha] += dt * h * (params_.q * totalRate + (1.0 - params_.q) * sameSystem);
	}
	if (st.relaxationPoint >= 0 && (!std::isfinite(st.A) || !std::all_of(st.g.begin(), st.g.end(),
		[](double g) { return std::isfinite(g) && g > 0; }))) {
		throw std::domain_error("RELAXATION invalid slip history");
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
