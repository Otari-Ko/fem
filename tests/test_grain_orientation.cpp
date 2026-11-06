// Region metadata and grain-orientation checks; argv[1] is the source root.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <memory>
#include <stdexcept>

#include "io/gmsh_reader.h"
#include "material/neo_hookean.h"

int main(int argc, char** argv)
{
	try {
		if (argc != 2) throw std::invalid_argument("expected source root");
		const auto path = std::filesystem::path(argv[1]) / "tests/fixtures/two_blocks_2d.msh";
		auto material = std::make_shared<NeoHookean>(1.0, 2.0);
		std::map<std::string, std::shared_ptr<MaterialModel>> materials{
			{"right", material}, {"left", material}};
		Mesh regions = readGmshMesh(path.string(), ProblemType::PlaneStrain,
			materials, 1.0, 0.0, false);
		Mesh plain = readGmshMesh(path.string(), ProblemType::PlaneStrain,
			material, 1.0, 0.0, false);
		bool ok = regions.regionNames() == std::vector<std::string>{"left", "right"}
			&& regions.elementRegion(0) == 0 && regions.elementRegion(1) == 1
			&& plain.regionNames().empty() && plain.elementRegion(1) == 0;
		ok &= readGmshVolumeGroupNames(path.string(), ProblemType::PlaneStrain)
			== std::vector<std::string>{"left", "right"};
		const auto cube = std::filesystem::path(argv[1]) / "examples/crystal_plasticity_single/cube.msh";
		ok &= readGmshVolumeGroupNames(cube.string(), ProblemType::ThreeDimensional)
			== std::vector<std::string>{"body"};
		try {
			(void)readGmshVolumeGroupNames(cube.string(), ProblemType::PlaneStrain);
			ok = false;
		} catch (const std::invalid_argument&) {}
		std::printf("%s\n", ok ? "PASS" : "FAIL");
		return ok ? EXIT_SUCCESS : EXIT_FAILURE;
	} catch (const std::exception& error) {
		std::printf("FAIL: %s\n", error.what());
		return EXIT_FAILURE;
	}
}
