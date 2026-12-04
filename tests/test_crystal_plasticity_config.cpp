// Exercise public config loading, parameter propagation and diagnostics.
#include <array>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

#include "io/json/config.h"
#include "material/crystal_plasticity.h"

// argv: example config, scratch JSON in build/. Only the scratch is written.
int main(int argc, char** argv)
{
	try {
		if (argc != 3) throw std::invalid_argument("usage: test_config <example> <scratch>");
		nlohmann::json doc;
		std::ifstream input(argv[1]);
		if (!input) throw std::runtime_error("cannot read example");
		input >> doc;
		const std::filesystem::path scratch(argv[2]);
		auto load = [&](const nlohmann::json& value) {
			{
				std::ofstream output(scratch);
				if (!(output << value.dump())) throw std::runtime_error("cannot write scratch config");
			}
			return loadRunConfig(scratch);
		};
		auto expectInvalid = [&](const nlohmann::json& value, const std::string& field) {
			try {
				(void)load(value);
				std::printf("FAIL: accepted invalid %s\n", field.c_str());
				return false;
			} catch (const std::invalid_argument& error) {
				const bool ok = std::string(error.what()).find(field) != std::string::npos;
				if (!ok) std::printf("FAIL: diagnostic for %s: %s\n", field.c_str(), error.what());
				return ok;
			}
		};
		bool ok = true;
		const auto example = loadRunConfig(argv[1]);
		ok &= example.materials.front().typeName == "crystal_plasticity";
		const CrystalPlasticityParams params{
			110003.0, 57001.0, 27002.0, 3.7, 2.3, 550.0, 61.0, 111.0, 1.2};
		auto varied = doc;
		varied["materials"]["body"]["params"] = {
			{"c11", params.c11}, {"c12", params.c12}, {"c44", params.c44},
			{"eta", params.eta}, {"p", params.p}, {"h0", params.h0},
			{"tau0", params.tau0}, {"taus", params.taus}, {"q", params.q}};
		using Flag = std::optional<bool>;
		for (const auto& [preserve, geometry] : std::array{
			std::pair{Flag{}, Flag{}}, std::pair{Flag{false}, Flag{false}},
			std::pair{Flag{true}, Flag{}}, std::pair{Flag{}, Flag{true}},
			std::pair{Flag{true}, Flag{true}}}) {
			auto settings = varied;
			auto& jsonParams = settings["materials"]["body"]["params"];
			if (preserve) jsonParams["preserve_plastic_volume"] = *preserve;
			if (geometry) jsonParams["use_elastic_slip_geometry"] = *geometry;
			auto cfg = load(settings);
			auto* model = dynamic_cast<CrystalPlasticity*>(cfg.materials.front().model.get());
			if (!model) throw std::runtime_error("wrong model type");
			auto expectedParams = params;
			expectedParams.preservePlasticVolume = preserve.value_or(false);
			expectedParams.useElasticSlipGeometry = geometry.value_or(false);
			CrystalPlasticity expected(expectedParams);
			auto actualState = model->createState();
			auto expectedState = expected.createState();
			for (int i = 1; i <= 100; ++i) {
				Matrix3d F = Matrix3d::Identity();
				F(0, 1) = 0.001 * i;
				F(0, 0) += 0.0005 * i;
				F(2, 2) -= 0.0002 * i;
				const Matrix3d stress = model->computeStressPk2nd(F, *actualState, 1e-3);
				const Matrix3d reference = expected.computeStressPk2nd(F, *expectedState, 1e-3);
				ok &= (stress - reference).norm() == 0.0;
			}
			const auto& actual = static_cast<const CrystalPlasticityState&>(*actualState);
			const auto& reference = static_cast<const CrystalPlasticityState&>(*expectedState);
			ok &= (actual.Fp - reference.Fp).norm() == 0.0
				&& actual.g == reference.g && actual.A == reference.A && actual.A > 0.0;
		}
		std::printf("  [numeric parameters and optional model flags propagated] %s\n", ok ? "PASS" : "FAIL");
		for (const auto* field : {"preserve_plastic_volume", "use_elastic_slip_geometry"}) {
			auto wrongFlag = doc;
			for (const auto& invalid : {nlohmann::json(1), nlohmann::json("true"), nlohmann::json(nullptr)}) {
				wrongFlag["materials"]["body"]["params"][field] = invalid;
				ok &= expectInvalid(wrongFlag, field);
			}
		}
		for (const auto* field : {"c11", "c12", "c44", "eta", "p", "h0", "tau0", "taus", "q"}) {
			auto missing = doc;
			missing["materials"]["body"]["params"].erase(field);
			ok &= expectInvalid(missing, field);
			auto wrongType = doc;
			wrongType["materials"]["body"]["params"][field] = "bad";
			ok &= expectInvalid(wrongType, field);
		}
		auto extra = doc;
		extra["materials"]["body"]["params"]["unexpected"] = 1.0;
		ok &= expectInvalid(extra, "unexpected");
		for (const auto& [field, value] : {
			std::pair{"c11", 60900.0}, {"c44", 0.0}, {"eta", 0.0},
			{"p", 0.0}, {"h0", -1.0}, {"tau0", 0.0}, {"taus", 60.0}}) {
			auto invalid = doc;
			invalid["materials"]["body"]["params"][field] = value;
			ok &= expectInvalid(invalid, field);
		}
		auto missingParams = doc;
		missingParams["materials"]["body"].erase("params");
		ok &= expectInvalid(missingParams, "params");
		auto wrongParams = doc;
		wrongParams["materials"]["body"]["params"] = nullptr;
		ok &= expectInvalid(wrongParams, "params");
		auto zeroHardening = doc;
		zeroHardening["materials"]["body"]["params"]["h0"] = 0.0;
		(void)load(zeroHardening);

		bool dampingOk = example.time.damping == 0.0 && example.time.massDamping == 0.0;
		auto withDamping = doc;
		for (double damping : {0.0, 12.5}) {
			withDamping["time"]["damping"] = damping;
			dampingOk &= load(withDamping).time.damping == damping;
		}
		for (const auto& invalid : {nlohmann::json(-1), nlohmann::json("1"),
			nlohmann::json(true), nlohmann::json(nullptr)}) {
			withDamping["time"]["damping"] = invalid;
			dampingOk &= expectInvalid(withDamping, "time.damping");
		}
		withDamping["time"]["mass_damping"] = 12.5;
		withDamping["time"]["damping"] = 0.0;
		dampingOk &= load(withDamping).time.massDamping == 12.5;
		withDamping["time"]["damping"] = 1.0;
		dampingOk &= expectInvalid(withDamping, "time.mass_damping");
		std::printf("  [time damping schemes] %s\n", dampingOk ? "PASS" : "FAIL");
		ok &= dampingOk;
		std::filesystem::remove(scratch);
		std::printf("%s\n", ok ? "PASS" : "FAIL");
		return ok ? EXIT_SUCCESS : EXIT_FAILURE;
	} catch (const std::exception& error) {
		std::printf("FAIL: %s\n", error.what());
		return EXIT_FAILURE;
	}
}
