// Region metadata and grain-orientation checks; argv[1] is the source root.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <cmath>
#include <numbers>
#include <map>
#include <memory>
#include <stdexcept>

#include "io/gmsh_reader.h"
#include "io/json/config.h"
#include "io/output_fields_standard.h"
#include "material/neo_hookean.h"
#include "material/crystal_plasticity.h"
#include "assembler/serial_assembler.h"
#include <Eigen/Geometry>

int main(int argc, char** argv)
{
	try {
		if (argc != 3) throw std::invalid_argument("expected source root and scratch JSON");
		const auto path = std::filesystem::path(argv[1]) / "tests/fixtures/two_blocks_2d.msh";
		auto material = std::make_shared<NeoHookean>(1.0, 2.0);
		std::map<std::string, std::shared_ptr<MaterialModel>> materials{
			{"right", material}, {"left", material}};
		Mesh regions = readGmshMesh(path.string(), ProblemType::PlaneStrain,
			materials, 1.0, 0.0, false);
		Mesh plain = readGmshMesh(path.string(), ProblemType::PlaneStrain,
			material, 1.0, 0.0, false);
		RegionIdField field;
		field.bindMesh(regions);
		double region0 = -1, region1 = -1;
		field.evaluate(*regions.elements()[0],regions.X0(),regions.u(),&region0);
		field.evaluate(*regions.elements()[1],regions.X0(),regions.u(),&region1);
		bool ok = regions.regionNames() == std::vector<std::string>{"left", "right"}
			&& regions.elementRegion(0) == 0 && regions.elementRegion(1) == 1
			&& plain.regionNames().empty() && plain.elementRegion(1) == 0;
		ok &= region0 == 0.0 && region1 == 1.0;
		ok &= readGmshVolumeGroupNames(path.string(), ProblemType::PlaneStrain)
			== std::vector<std::string>{"left", "right"};
		const auto cube = std::filesystem::path(argv[1]) / "examples/crystal_plasticity_single/cube.msh";
		ok &= readGmshVolumeGroupNames(cube.string(), ProblemType::ThreeDimensional)
			== std::vector<std::string>{"body"};
		try {
			(void)readGmshVolumeGroupNames(cube.string(), ProblemType::PlaneStrain);
			ok = false;
		} catch (const std::invalid_argument&) {}
		const Matrix3d Q = eulerBungeOrientation(0.4, 0.7, 1.2);
		ok &= (Q.transpose()*Q - Matrix3d::Identity()).norm() < 1e-12;
		ok &= std::abs(Q.determinant() - 1.0) < 1e-12;
		ok &= (eulerBungeOrientation(0,0,0) - Matrix3d::Identity()).norm() == 0;
		ok &= (eulerBungeOrientation(0,std::numbers::pi/2,0)
			- Eigen::AngleAxisd(std::numbers::pi/2,Vector3d::UnitX()).toRotationMatrix()).norm() < 1e-12;
		const Matrix3d g = Q.transpose();
		ConstantOrientation constant(Q);
		ok &= (constant.frameAt(Vector3d(1,2,3)) - Q).norm() == 0.0;
		try { ConstantOrientation invalid(Matrix3d::Zero()); ok = false; }
		catch (const std::invalid_argument&) {}
		auto crystal = std::make_shared<CrystalPlasticity>(CrystalPlasticityParams{
			107300,60900,28300,5,2,534,60,108,1.4});
		std::map<std::string,std::shared_ptr<MaterialModel>> crystals{{"left",crystal},{"right",crystal}};
		Mesh grains = readGmshMesh(path.string(),ProblemType::PlaneStrain,crystals,1.0,0.0,false);
		Mesh single = readGmshMesh(path.string(),ProblemType::PlaneStrain,crystal,1.0,0.0,false);
		auto frame = std::make_shared<ConstantOrientation>(Q);
		for (Mesh* mesh : {&grains,&single}) {
			for (auto& element : mesh->elements()) element->setOrientation(frame);
			for (int n = 0; n < mesh->numNodes(); ++n) {
				mesh->u()(2*n) = 0.02*mesh->X0()(2*n+1) + 0.01*mesh->X0()(2*n);
				mesh->u()(2*n+1) = -0.005*mesh->X0()(2*n+1);
			}
		}
		SerialAssembler assembler;
		VectorXd fGrains, fSingle;
		assembler.assembleInternalForce(grains,1e-4,fGrains);
		assembler.assembleInternalForce(single,1e-4,fSingle);
		const double forceError = (fGrains-fSingle).norm()/fSingle.norm();
		ok &= forceError < 1e-12;
		ok &= grains.elements()[0]->gaussPointState(0).odqvist > 0;
		std::printf("  [same-orientation grains] relative force error=%.3e\n",forceError);
		ok &= (eulerBungeOrientation(std::atan2(g(2,0),-g(2,1)),
			std::acos(g(2,2)), std::atan2(g(0,2),g(1,2))) - Q).norm() < 1e-12;
		const std::filesystem::path scratch(argv[2]);
		const auto csv = scratch.parent_path() / "grain_orientation_test.csv";
		nlohmann::json doc;
		std::ifstream example(std::filesystem::path(argv[1]) / "examples/crystal_plasticity_single/shear.json");
		example >> doc;
		auto load = [&](const nlohmann::json& value) {
			{ std::ofstream output(scratch); output << value; }
			return loadRunConfig(scratch);
		};
		doc["materials"]["body"]["groups"] = {"grain_*", "left"};
		doc["materials"]["body"]["orientation"] = {{"type","euler_bunge"},{"angles",{0.4,0.7,1.2}}};
		auto cfg = load(doc);
		ok &= cfg.materials[0].groups->size() == 2;
		ok &= ((*cfg.materials[0].eulerOrientation) - Q).norm() < 1e-12;
		for (const auto& invalid : {
			nlohmann::json{{"type","euler_bunge"}},
			nlohmann::json{{"type","euler_bunge"},{"angles",{0,0,0}},{"file","unused.csv"}},
			nlohmann::json{{"type","euler_bunge"},{"angles",{0,0}}},
			nlohmann::json{{"type","euler_bunge"},{"angles",{0,"bad",0}}},
			nlohmann::json{{"type","euler_bunge"},{"file",42}}}) {
			auto bad = doc;
			bad["materials"]["body"]["orientation"] = invalid;
			try { (void)load(bad); ok = false; } catch (const std::invalid_argument&) {}
		}
		for (const auto& invalid : {nlohmann::json("grain_*"), nlohmann::json::array({42}),
			nlohmann::json::array({""}), nlohmann::json::array({"grain_**"})}) {
			auto bad = doc;
			bad["materials"]["body"]["groups"] = invalid;
			try { (void)load(bad); ok = false; } catch (const std::invalid_argument&) {}
		}
		doc["materials"]["body"]["orientation"] = {{"type","euler_bunge"},{"file",csv.filename().string()}};
		{ std::ofstream output(csv); output << "group,phi1,Phi,phi2\r\nleft,0.4,0.7,1.2\r\nright,0,0,0\r\n"; }
		cfg = load(doc);
		ok &= cfg.materials[0].grainOrientations.size() == 2;
		ok &= (cfg.materials[0].grainOrientations.at("left") - Q).norm() < 1e-12;
		for (const auto* invalid : {
			"bad header\n", "group,phi1,Phi,phi2\n", "group,phi1,Phi,phi2\n,0,0,0\n",
			"group,phi1,Phi,phi2\na,0,0,0\na,1,0,0\n",
			"group,phi1,Phi,phi2\na,0,0\n", "group,phi1,Phi,phi2\na,0,0,0,1\n",
			"group,phi1,Phi,phi2\na,nan,0,0\n", "group,phi1,Phi,phi2\na,1x,0,0\n"}) {
			{ std::ofstream output(csv); output << invalid; }
			try { (void)load(doc); ok = false; } catch (const std::invalid_argument&) {}
		}
		std::filesystem::remove(csv);
		std::filesystem::remove(scratch);
		std::printf("%s\n", ok ? "PASS" : "FAIL");
		return ok ? EXIT_SUCCESS : EXIT_FAILURE;
	} catch (const std::exception& error) {
		std::printf("FAIL: %s\n", error.what());
		return EXIT_FAILURE;
	}
}
