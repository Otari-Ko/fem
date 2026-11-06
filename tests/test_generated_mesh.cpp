// Generated 2D/3D mesh geometry, grain coverage, boundaries and converted angles.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>

#include <Eigen/Geometry>

#include "element/hex8.h"
#include "element/quad4.h"
#include "io/gmsh_reader.h"
#include "io/json/config.h"
#include "material/neo_hookean.h"

namespace {

void require(bool ok, const char* message)
{
	if (!ok) throw std::runtime_error(message);
}

void checkMesh(const std::filesystem::path& path, int dim)
{
	const std::array<int, 3> cells{4, 3, 2};
	const std::array<double, 3> size{2, 1.5, 1};
	const auto problem = dim == 2 ? ProblemType::PlaneStrain : ProblemType::ThreeDimensional;
	const auto names = readGmshVolumeGroupNames(path.string(), problem);
	require(names == std::vector<std::string>{"grain_0001", "grain_0002", "grain_0003", "grain_0004"},
		"incorrect grain names/count");
	auto material = std::make_shared<NeoHookean>(1, 2);
	std::map<std::string, std::shared_ptr<MaterialModel>> materials;
	for (const auto& name : names) materials.emplace(name, material);
	Mesh mesh = readGmshMesh(path.string(), problem, materials, 1.0, 0.0, false);
	require(mesh.dim() == dim && mesh.numElements() == (dim == 2 ? 12 : 24)
		&& mesh.numNodes() == (dim == 2 ? 20 : 60), "incorrect mesh dimensions/counts");
	require(mesh.regionNames() == names, "lost region names");
	std::array<int, 4> grainCounts{};
	double volume = 0;
	for (int e = 0; e < mesh.numElements(); ++e) {
		const int region = mesh.elementRegion(e);
		require(region >= 0 && region < 4, "element outside grain registry");
		++grainCounts[region];
		VectorXd mass;
		mesh.elements()[e]->computeLumpedMass(mesh.X0(), 1.0, mass);
		const double v = mass.sum()/dim;
		require(std::abs(v - (dim == 2 ? 0.25 : 0.125)) < 1e-13, "incorrect cell measure");
		volume += v;
	}
	for (int count : grainCounts) require(count > 0, "empty grain emitted");
	require(std::abs(volume - 3.0) < 1e-12, "incorrect total block measure");
	std::set<std::pair<int, int>> exterior;
	for (int axis = 0; axis < dim; ++axis) {
		int nFacets = 1, nNodes = 1;
		for (int a = 0; a < dim; ++a) if (a != axis) {
			nFacets *= cells[a];
			nNodes *= cells[a] + 1;
		}
		for (int side = 0; side < 2; ++side) {
			const auto name = std::string(1, "xyz"[axis]) + (side ? "max" : "min");
			const double target = side ? size[axis] : 0;
			require(mesh.hasNodeSet(name) && mesh.hasFacetSet(name), "missing exterior group");
			require(static_cast<int>(mesh.nodeSet(name).size()) == nNodes, "incorrect boundary node count");
			require(static_cast<int>(mesh.facetSet(name).size()) == nFacets, "incorrect boundary facet count");
			for (int n : mesh.nodeSet(name))
				require(std::abs(mesh.X0()(dim*n+axis) - target) < 1e-13, "node off boundary plane");
			for (const auto& facet : mesh.facetSet(name)) {
				require(exterior.emplace(facet.elemId, facet.localFaceId).second, "duplicate exterior facet");
				const auto& parent = *mesh.elements().at(facet.elemId);
				for (int i = 0; i < (dim == 2 ? 2 : 4); ++i) {
					const int local = dim == 2 ? Quad4::EDGE_NODES.at(facet.localFaceId)[i]
						: Hex8::FACE_NODES.at(facet.localFaceId)[i];
					const int n = parent.nodeIds()[local];
					require(std::abs(mesh.X0()(dim*n+axis) - target) < 1e-13, "facet off boundary plane");
				}
			}
		}
	}
	std::printf("  %dD: %lld cells, %zu grains, measure=%.15g, %zu exterior facets\n",
		dim, (long long)mesh.numElements(), names.size(), volume, exterior.size());
}

void checkConvertedAngles(const std::filesystem::path& path)
{
	std::ifstream in(path);
	std::string line;
	std::getline(in, line);
	require(line == "group,phi1,Phi,phi2", "incorrect CSV header");
	int count = 0;
	const double original[2][3] = {{1.01, 1.70, 2.97}, {0.12, 1.95, 5.12}};
	while (std::getline(in, line)) {
		std::istringstream row(line);
		std::string name, value;
		std::getline(row, name, ',');
		char expected[32];
		std::snprintf(expected, sizeof(expected), "grain_%04d", count + 1);
		require(name == expected, "incorrect converted grain name");
		double angles[3];
		for (double& angle : angles) { std::getline(row, value, ','); angle = std::stod(value); }
		if (count < 2) {
			const auto& a = original[count];
			const Matrix3d R = (Eigen::AngleAxisd(a[2], Vector3d::UnitZ())
				* Eigen::AngleAxisd(-a[1], Vector3d::UnitY())
				* Eigen::AngleAxisd(-a[0], Vector3d::UnitZ())).toRotationMatrix();
			require((eulerBungeOrientation(angles[0], angles[1], angles[2]) - R).norm() < 1e-12,
				"converted CSV does not match Kolobenko convention");
		}
		++count;
	}
	require(count == 163, "incorrect converted CSV row count");
}

} // namespace

int main(int argc, char** argv)
{
	try {
		if (argc != 3) throw std::invalid_argument("expected source root and fixture directory");
		for (int dim : {2, 3}) checkMesh(std::filesystem::path(argv[2])
			/ ("generated_" + std::to_string(dim) + "d.msh"), dim);
		checkConvertedAngles(std::filesystem::path(argv[1])
			/ "examples/polycrystal_shear_2d/kolobenko_grains_bunge.csv");
		std::printf("PASS\n");
		return EXIT_SUCCESS;
	} catch (const std::exception& error) {
		std::printf("FAIL: %s\n", error.what());
		return EXIT_FAILURE;
	}
}
