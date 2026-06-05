// Multi-material gmsh + Mesh path.
//
// Fixture: two_blocks_2d.msh — two unit Quad4 elements sitting side by
// side, each in its own PhysicalSurface group ("left" and "right").
//
// Verifies:
//   (1) readGmshMesh(map) loads the mesh without error;
//   (2) every gmsh group ↔ JSON material name match is enforced — the
//       mesh carries 2 distinct materials in its registry;
//   (3) each element is bound to the correct material by group name
//       (the "left" element sees the soft material, the "right" element
//       sees the stiff material);
//   (4) negative test: omitting one of the JSON materials raises with a
//       clear message;
//   (5) negative test: adding an extra JSON material with no matching
//       gmsh group also raises.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>

#include "core/types.h"
#include "element/element.h"
#include "io/gmsh_reader.h"
#include "material/neo_hookean.h"

namespace {

constexpr const char* kFixture = "tests/fixtures/two_blocks_2d.msh";

bool nearlyEqual(double a, double b, double rel = 1e-12) {
	return std::abs(a - b) <= rel * std::max({1.0, std::abs(a), std::abs(b)});
}

} // namespace

int main()
{
	int failures = 0;

	// Two distinct shear moduli so we can tell the materials apart.
	const double muLeft  = 1.0e6;
	const double muRight = 1.0e9;
	const double k       = 5.0e9;

	auto softLeft  = std::make_shared<NeoHookean>(muLeft,  k);
	auto stiffRight = std::make_shared<NeoHookean>(muRight, k);

	// --- (1) + (2) + (3): happy path ---
	try {
		std::map<std::string, std::shared_ptr<MaterialModel>> mats;
		mats["left"]  = softLeft;
		mats["right"] = stiffRight;

		Mesh mesh = readGmshMesh(
			kFixture,
			ProblemType::PlaneStrain,
			mats,
			/*density=*/1000.0,
			/*hourglassStiffness=*/0.0,
			/*useReducedIntegration=*/true);

		if (mesh.numElements() != 2) {
			std::printf("FAIL: expected 2 elements, got %lld\n",
				(long long)mesh.numElements());
			++failures;
		}
		if (mesh.materials().size() != 2) {
			std::printf("FAIL: expected 2 materials in registry, got %zu\n",
				mesh.materials().size());
			++failures;
		}

		// The fixture writes the "left" element first (elemTag=1 in
		// $Elements block 1) and "right" second. Their pointer-identity
		// against the original shared_ptrs is the cleanest binding check.
		const auto& elems = mesh.elements();
		const NeoHookean* leftMat =
			dynamic_cast<const NeoHookean*>(&elems[0]->material());
		const NeoHookean* rightMat =
			dynamic_cast<const NeoHookean*>(&elems[1]->material());

		if (!leftMat || !nearlyEqual(leftMat->mu(), muLeft)) {
			std::printf("FAIL: elem[0] not bound to 'left' material "
				"(mu = %.3e expected, got %.3e)\n",
				muLeft, leftMat ? leftMat->mu() : 0.0);
			++failures;
		}
		if (!rightMat || !nearlyEqual(rightMat->mu(), muRight)) {
			std::printf("FAIL: elem[1] not bound to 'right' material "
				"(mu = %.3e expected, got %.3e)\n",
				muRight, rightMat ? rightMat->mu() : 0.0);
			++failures;
		}
	} catch (const std::exception& e) {
		std::printf("FAIL: unexpected exception on happy path: %s\n", e.what());
		++failures;
	}

	// --- (4): missing JSON material for an existing gmsh group ---
	try {
		std::map<std::string, std::shared_ptr<MaterialModel>> mats;
		mats["left"] = softLeft;
		// no "right" — should throw

		(void)readGmshMesh(kFixture, ProblemType::PlaneStrain, mats,
			1000.0, 0.0, true);
		std::printf("FAIL: missing 'right' material should have raised\n");
		++failures;
	} catch (const std::runtime_error& e) {
		const std::string msg = e.what();
		if (msg.find("right") == std::string::npos) {
			std::printf("FAIL: error message should name the missing group "
				"'right', got: %s\n", e.what());
			++failures;
		}
	}

	// --- (5): orphan JSON material not matched to any gmsh group ---
	try {
		std::map<std::string, std::shared_ptr<MaterialModel>> mats;
		mats["left"]  = softLeft;
		mats["right"] = stiffRight;
		mats["middle"] = softLeft;  // not in the .msh

		(void)readGmshMesh(kFixture, ProblemType::PlaneStrain, mats,
			1000.0, 0.0, true);
		std::printf("FAIL: orphan 'middle' material should have raised\n");
		++failures;
	} catch (const std::runtime_error& e) {
		const std::string msg = e.what();
		if (msg.find("middle") == std::string::npos) {
			std::printf("FAIL: error message should name the orphan material "
				"'middle', got: %s\n", e.what());
			++failures;
		}
	}

	std::printf("test_multi_material_2d: %s (%d failures)\n",
		failures == 0 ? "PASS" : "FAIL", failures);
	return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
