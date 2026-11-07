// Material-point checks against the independent Fortran histories and
// the elastic, read-only, frame-indifference and volume contracts.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <numbers>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Geometry>

#include "material/crystal_plasticity.h"

namespace {

constexpr CrystalPlasticityParams kParams{
	107300.0, 60900.0, 28300.0, 5.0, 2.0, 534.0, 60.0, 108.0, 1.4};

// Parse a numeric CSV row; reject missing, extra and non-finite values.
std::vector<double> readValues(const std::string& line, std::size_t count)
{
	std::istringstream input(line);
	std::string field;
	std::vector<double> values;
	while (std::getline(input, field, ',')) {
		std::size_t used = 0;
		const double value = std::stod(field, &used);
		if (used != field.size() || !std::isfinite(value))
			throw std::runtime_error("invalid CSV value");
		values.push_back(value);
	}
	if (values.size() != count || line.ends_with(','))
		throw std::runtime_error("invalid CSV column count");
	return values;
}

// Read nine row-major CSV entries without relying on Eigen storage order.
Matrix3d readMatrix(const std::vector<double>& row, int start)
{
	Matrix3d result;
	for (int i = 0; i < 3; ++i)
		for (int j = 0; j < 3; ++j) result(i, j) = row.at(start + 3 * i + j);
	return result;
}

// Relative tensor error; the exactly undeformed row is handled separately.
double relativeError(const Matrix3d& value, const Matrix3d& expected)
{
	if (expected.norm() == 0.0) return value.norm() == 0.0 ? 0.0 : INFINITY;
	return (value - expected).norm() / expected.norm();
}

// Compare every accepted step, including all signed resistances, in lab axes.
bool checkReference(CrystalPlasticity& material, const std::filesystem::path& path)
{
	std::ifstream input(path);
	if (!input) throw std::runtime_error("cannot open " + path.string());
	std::string header, line;
	std::getline(input, header);
	std::string expectedHeader = "step,t,dt";
	for (const auto* prefix : {"F", "PK2", "Fp"})
		for (int i = 1; i <= 3; ++i)
			for (int j = 1; j <= 3; ++j)
				expectedHeader += std::format(",{}{}{}", prefix, i, j);
	expectedHeader += ",A";
	for (int a = 1; a <= 2 * kNumSlipSystems; ++a)
		expectedHeader += std::format(",g{}", a);
	if (header != expectedHeader) throw std::runtime_error("unexpected CSV header");
	std::getline(input, line);
	if (!line.starts_with("# kolobenko_angles,"))
		throw std::runtime_error("missing Kolobenko angles");
	const auto angles = readValues(line.substr(line.find(',') + 1), 3);
	const Matrix3d R = (Eigen::AngleAxisd(angles[2], Vector3d::UnitZ())
		* Eigen::AngleAxisd(-angles[1], Vector3d::UnitY())
		* Eigen::AngleAxisd(-angles[0], Vector3d::UnitZ())).toRotationMatrix();
	auto state = material.createState();
	auto& st = static_cast<CrystalPlasticityState&>(*state);
	std::array<double, 4> maximum{};
	bool ok = true;
	int rows = 0;
	while (std::getline(input, line)) {
		const auto row = readValues(line, 31 + 2 * kNumSlipSystems);
		if (row[0] != rows) throw std::runtime_error("non-sequential CSV steps");
		const Matrix3d F = readMatrix(row, 3);
		// R^T I R is analytically I; keep the zero-strain row exact to avoid ghost stress.
		const Matrix3d Floc = rows == 0 ? Matrix3d(Matrix3d::Identity())
			: Matrix3d(R.transpose() * F * R);
		if (rows == 0 && (F - Matrix3d::Identity()).norm() != 0.0)
			throw std::runtime_error("initial CSV F must be I");
		const Matrix3d stress = R * material.computeStressPk2nd(Floc, st, row[2]) * R.transpose();
		std::array<double, 4> error{
			relativeError(stress, readMatrix(row, 12)),
			relativeError(R * st.Fp * R.transpose(), readMatrix(row, 21)),
			std::abs(st.A - row[30]) / std::max(std::abs(row[30]), 1e-12), 0.0};
		for (int a = 0; a < 2 * kNumSlipSystems; ++a) {
			const double delta = std::abs(st.g[a] - row[31 + a])
				/ std::max(std::abs(row[31 + a]), 1e-12);
			error[3] = std::isfinite(delta) ? std::max(error[3], delta) : INFINITY;
		}
		for (std::size_t i = 0; i < error.size(); ++i) {
			if (!(error[i] < 1e-9)) {
				if (ok) std::printf("  first mismatch: %s step=%d quantity=%zu err=%.3e\n",
					path.stem().c_str(), rows, i, error[i]);
				ok = false;
			}
			maximum[i] = std::max(maximum[i], error[i]);
		}
		ok &= st.odqvist == st.A;
		++rows;
	}
	const int expectedRows = path.stem() == "tension_rot_a" ? 101 : 201;
	ok &= rows == expectedRows;
	std::printf("  [%s] rows=%d max relative errors: PK2=%.3e Fp=%.3e A=%.3e g=%.3e %s\n",
		path.stem().c_str(), rows, maximum[0], maximum[1], maximum[2], maximum[3], ok ? "PASS" : "FAIL");
	return ok;
}

// Advance unit-rate simple shear in crystal axes, optionally tracking peak volume error.
CrystalPlasticityState integrateShear(
	CrystalPlasticity& material, double dt, int steps, double* maxVolumeError = nullptr)
{
	auto state = material.createState();
	const auto& st = static_cast<const CrystalPlasticityState&>(*state);
	if (maxVolumeError) *maxVolumeError = 0.0;
	for (int i = 1; i <= steps; ++i) {
		Matrix3d F = Matrix3d::Identity();
		F(0, 1) = i * dt;
		material.computeStressPk2nd(F, *state, dt);
		if (maxVolumeError) {
			const double error = std::abs(st.Fp.determinant() - 1.0);
			if (!std::isfinite(error)) throw std::runtime_error("non-finite det(Fp) during shear");
			*maxVolumeError = std::max(*maxVolumeError, error);
		}
	}
	return st;
}

// Both shear signs below yield must match an independent cubic elastic law.
bool checkElastic(CrystalPlasticity& material)
{
	bool ok = true;
	for (double gamma : {-1e-5, 1e-5}) {
		auto state = material.createState();
		const auto& st = static_cast<const CrystalPlasticityState&>(*state);
		Matrix3d F = Matrix3d::Identity();
		F(0, 1) = gamma;
		const Matrix3d E = 0.5 * (F.transpose() * F - Matrix3d::Identity());
		Matrix3d expected = 2.0 * kParams.c44 * E;
		for (int i = 0; i < 3; ++i)
			expected(i, i) = (kParams.c11 - kParams.c12) * E(i, i) + kParams.c12 * E.trace();
		const Matrix3d stress = material.computeStressPk2nd(F, *state, 1e-3);
		const double error = relativeError(stress, expected);
		ok &= error < 1e-8 && st.Fp.isIdentity(0.0) && st.A == 0.0 && st.odqvist == 0.0;
		for (double g : st.g) ok &= g == kParams.tau0;
		std::printf("  [elastic gamma=%+.1e] relative error=%.3e\n", gamma, error);
	}
	return ok;
}

// Snapshot bytes of the same object, including caches and padding; neither
// probe nor a zero-step commit may change any of them, even after plasticity.
bool checkReadOnly(CrystalPlasticity& material, CrystalPlasticityState state)
{
	state.T_cauchy.setConstant(7.0);
	std::array<unsigned char, sizeof(state)> before;
	std::memcpy(before.data(), &state, before.size());
	Matrix3d F = Matrix3d::Identity();
	F(0, 1) = 0.25;
	F(2, 2) = 1.01;
	const Matrix3d probe = material.computeStressPk2ndProbe(F, state);
	const bool probeOk = std::memcmp(before.data(), &state, before.size()) == 0;
	const Matrix3d stress = material.computeStressPk2nd(F, state, 0.0);
	const bool zeroOk = std::memcmp(before.data(), &state, before.size()) == 0
		&& (stress - probe).norm() == 0.0;
	std::printf("  [probe bytes] %s; [dt=0 bytes and stress] %s\n",
		probeOk ? "PASS" : "FAIL", zeroOk ? "PASS" : "FAIL");
	return probeOk && zeroOk;
}

// Superpose reproducible random spatial rotations on an active plastic step.
bool checkObjectivity(CrystalPlasticity& material, const CrystalPlasticityState& seed)
{
	std::mt19937_64 random(20261106);
	std::uniform_real_distribution<double> uniform(-1.0, 1.0);
	Matrix3d F;
	F << 1.02, 0.201, 0.01, -0.02, 0.99, 0.03, 0.01, 0.0, 1.01;
	CrystalPlasticityState plain = seed;
	const Matrix3d expected = material.computeStressPk2nd(F, plain, 1e-3);
	double maximum = 0.0;
	bool ok = plain.A > seed.A;
	for (int i = 0; i < 8; ++i) {
		const Vector3d axis(uniform(random), uniform(random), uniform(random));
		const Matrix3d W = Eigen::AngleAxisd(std::numbers::pi * uniform(random),
			axis.normalized()).toRotationMatrix();
		CrystalPlasticityState rotated = seed;
		const Matrix3d actual = material.computeStressPk2nd(W * F, rotated, 1e-3);
		const double error = relativeError(actual, expected);
		ok &= error < 1e-10 && relativeError(rotated.Fp, plain.Fp) < 1e-10
			&& std::abs(rotated.A - plain.A) < 1e-10;
		for (std::size_t a = 0; a < plain.g.size(); ++a) {
			ok &= std::abs(rotated.g[a] - plain.g[a]) < 1e-10 * plain.g[a];
		}
		maximum = std::max(maximum, error);
	}
	std::printf("  [objectivity, 8 rotations] max relative error=%.3e\n", maximum);
	return ok;
}

// Compare volume drift over the same history at dt and dt/2.
bool checkVolume(CrystalPlasticity& material, const CrystalPlasticityState& coarse)
{
	const auto fine = integrateShear(material, 5e-4, 400);
	const double coarseError = std::abs(coarse.Fp.determinant() - 1.0);
	const double fineError = std::abs(fine.Fp.determinant() - 1.0);
	std::printf("  [volume] |det Fp-1|: dt=1e-3 %.9e, dt=5e-4 %.9e; ratio=%.6f\n",
		coarseError, fineError, fineError / coarseError);
	return coarseError < 1e-3 && fineError < 1e-3 && fineError < coarseError;
}

// Check normalized plastic shear, elastic unloading and atomic rejection.
bool checkPreservedVolume()
{
	auto params = kParams;
	params.preservePlasticVolume = true;
	CrystalPlasticity material(params);
	double coarseError, fineError;
	const auto coarse = integrateShear(material, 1e-3, 200, &coarseError);
	const auto fine = integrateShear(material, 5e-4, 400, &fineError);
	std::printf("  [preserved volume] peak |det Fp-1|: dt=1e-3 %.3e, dt=5e-4 %.3e\n",
		coarseError, fineError);
	bool ok = coarseError < 1e-12 && fineError < 1e-12
		&& coarse.A > 0.0 && fine.A > 0.0
		&& !coarse.Fp.isIdentity(1e-3) && !fine.Fp.isIdentity(1e-3);
	ok &= checkElastic(material);
	ok &= checkReadOnly(material, coarse);
	ok &= checkObjectivity(material, coarse);

	auto state = coarse;
	std::array<unsigned char, sizeof(state)> before;
	std::memcpy(before.data(), &state, before.size());
	const Matrix3d unloadedF = coarse.Fp;
	material.computeStressPk2nd(unloadedF, state, 1e-3);
	const bool unloaded = std::memcmp(before.data(), &state, before.size()) == 0;

	Matrix3d F = Matrix3d::Identity();
	F(0, 1) = 0.3;
	bool rejected = false;
	try {
		material.computeStressPk2nd(F, state, std::numeric_limits<double>::max());
	} catch (const std::domain_error& error) {
		rejected = std::string(error.what()).find("det(Fp)") != std::string::npos
			&& std::memcmp(before.data(), &state, before.size()) == 0;
	}
	std::printf("  [elastic unloading] %s; [invalid trial unchanged] %s\n",
		unloaded ? "PASS" : "FAIL", rejected ? "PASS" : "FAIL");
	return ok && unloaded && rejected;
}

// Activate one signed system at a time and compute its rate in spatial axes.
bool checkElasticSlipGeometry()
{
	auto params = kParams;
	params.useElasticSlipGeometry = true;
	CrystalPlasticity material(params);
	const auto virgin = material.createState();
	const Vector3d s = Vector3d(0, 1, -1).normalized();
	const Vector3d m = Vector3d(1, 1, 1).normalized();
	constexpr double dt = 1e-4;
	Matrix3d Fp0 = Matrix3d::Identity();
	Fp0(1, 0) = 0.04;
	std::array<Matrix3d, 2> elastic;
	elastic[0] << 1.04, 0.08, -0.01, -0.015, 0.985, 0.045, 0.02, -0.025, 0.99;
	elastic[1] << 0.985, 0.02, 0.035, -0.02, 0.96, -0.05, 0.01, 0.025, 1.04;
	bool ok = true;
	for (int direction = 0; direction < 2; ++direction) {
		const double sign = direction == 0 ? 1.0 : -1.0;
		const auto& Fe = elastic[direction];
		const Matrix3d Se = material.computeStressPk2ndProbe(Fe, *virgin);
		const Matrix3d tau = Fe * Se * Fe.transpose();
		const Vector3d spatialDirection = Fe * (sign * s);
		const Vector3d spatialNormal = Fe.inverse().transpose() * m;
		const double resolved = spatialDirection.dot(tau * spatialNormal);
		const double increment = (dt / params.eta) * (std::pow(resolved / params.tau0, params.p) - 1.0);
		const Matrix3d expectedFp = Fp0 + increment * (sign * s) * m.transpose() * Fp0;

		auto state = material.createState();
		auto& st = static_cast<CrystalPlasticityState&>(*state);
		st.Fp = Fp0;
		st.g.fill(1e6);
		st.g[direction * kNumSlipSystems] = params.tau0;
		const Matrix3d F = Fe * Fp0;
		const Matrix3d stress = material.computeStressPk2nd(F, st, dt);
		const double fpError = relativeError(st.Fp, expectedFp);
		const double slipError = std::abs(st.A - increment) / increment;
		ok &= resolved > params.tau0 && fpError < 1e-12 && slipError < 1e-12
			&& stress.allFinite() && st.odqvist == st.A;
		std::printf("  [elastic slip sign=%+.0f] resolved=%.6f MPa; Fp error=%.3e, slip error=%.3e\n",
			sign, resolved, fpError, slipError);
	}
	ok &= checkElastic(material);
	const auto seed = integrateShear(material, 1e-3, 200);
	ok &= checkReadOnly(material, seed);
	ok &= checkObjectivity(material, seed);

	params.preservePlasticVolume = true;
	CrystalPlasticity combined(params);
	double maxVolumeError;
	const auto normalized = integrateShear(combined, 1e-3, 200, &maxVolumeError);
	std::printf("  [elastic slip and preserved volume] peak |det Fp-1|=%.3e\n", maxVolumeError);
	return ok && seed.A > 0.0 && normalized.A > 0.0 && maxVolumeError < 1e-12;
}

// Reject a zero viscosity, a zero hardening denominator, a non-finite and a negative ratio.
bool checkParameters()
{
	std::array<CrystalPlasticityParams, 4> invalid{kParams, kParams, kParams, kParams};
	invalid[0].eta = 0.0;
	invalid[1].taus = kParams.tau0;
	invalid[2].q = std::numeric_limits<double>::quiet_NaN();
	invalid[3].q = -0.5;
	const std::array<const char*, 4> fields{"eta", "taus", "q", "q"};
	bool ok = true;
	for (std::size_t i = 0; i < invalid.size(); ++i) {
		try {
			CrystalPlasticity bad(invalid[i]);
			ok = false;
		} catch (const std::invalid_argument& error) {
			ok &= std::string(error.what()).find(fields[i]) != std::string::npos;
		}
	}
	std::printf("  [parameter validation] %s\n", ok ? "PASS" : "FAIL");
	return ok;
}

} // namespace

// Run the material checks and constructor validation; argv[1] is the
// fixture directory, supplied by CTest independently of the working directory.
int main(int argc, char** argv)
{
	try {
		if (argc != 2) throw std::invalid_argument("usage: test_crystal_plasticity <fixtures>");
		std::printf("=== test_crystal_plasticity ===\n");
		std::printf("  [slip table] norms and orthogonality checked by static_assert in model\n");
		CrystalPlasticity material(kParams);
		bool ok = true;
		for (const auto* name : {"shear_identity", "shear_rot_a", "shear_rot_b", "tension_rot_a", "mixed_rot_b"})
			ok &= checkReference(material, std::filesystem::path(argv[1]) / (std::string(name) + ".csv"));
		ok &= checkElastic(material);
		const auto seed = integrateShear(material, 1e-3, 200);
		ok &= checkReadOnly(material, seed);
		ok &= checkObjectivity(material, seed);
		ok &= checkVolume(material, seed);
		ok &= checkPreservedVolume();
		ok &= checkElasticSlipGeometry();
		ok &= checkParameters();
		std::printf("%s\n", ok ? "PASS" : "FAIL");
		return ok ? EXIT_SUCCESS : EXIT_FAILURE;
	} catch (const std::exception& error) {
		std::printf("FAIL: %s\n", error.what());
		return EXIT_FAILURE;
	}
}
