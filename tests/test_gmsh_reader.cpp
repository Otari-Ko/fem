// Read meshes/cook_membrane_2d.msh and verify the loader's basic invariants:
//   * mesh dim and counts are reasonable;
//   * all three physical groups ("fixed", "loaded", "body") are exposed;
//   * boundary groups produce both node sets AND facet sets;
//   * boundary node coordinates lie on the expected geometric edges;
//   * each facet really resolves to a parent Quad4 with that edge.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>

#include "core/types.h"
#include "element/element.h"
#include "io/gmsh_reader.h"
#include "material/neo_hookean.h"

namespace {

bool nodeOnLine(const VectorXd& X, int dim, int nodeId, int axis, double target,
	double tol)
{
	return std::abs(X(dim * nodeId + axis) - target) < tol;
}

} // namespace

int main()
{
	auto material = std::make_shared<NeoHookean>(3.846e5, 8.333e5);

	Mesh mesh = readGmshMesh(
		"examples/meshes/cook_membrane_2d.msh",
		ProblemType::PlaneStrain,
		material,
		/*density=*/1000.0,
		/*hourglassStiffness=*/0.0,
		/*useReducedIntegration=*/true);

	// --- Dim and counts ----------------------------------------------------
	if (mesh.dim() != 2) {
		std::printf("FAIL: dim = %d (expected 2)\n", mesh.dim());
		return EXIT_FAILURE;
	}
	if (mesh.numNodes() <= 0 || mesh.numElements() <= 0) {
		std::printf("FAIL: empty mesh (nodes=%lld, elems=%lld)\n",
			(long long)mesh.numNodes(), (long long)mesh.numElements());
		return EXIT_FAILURE;
	}

	// --- Required physical groups -----------------------------------------
	for (const char* name : {"fixed", "loaded", "body"}) {
		if (!mesh.hasNodeSet(name)) {
			std::printf("FAIL: missing node set '%s'\n", name);
			return EXIT_FAILURE;
		}
	}
	for (const char* name : {"fixed", "loaded"}) {
		if (!mesh.hasFacetSet(name)) {
			std::printf("FAIL: missing facet set '%s'\n", name);
			return EXIT_FAILURE;
		}
	}

	// --- "fixed" lies on x = 0 --------------------------------------------
	const VectorXd& X = mesh.X0();
	const int dim = mesh.dim();
	const double tol = 1e-9;
	for (int n : mesh.nodeSet("fixed")) {
		if (!nodeOnLine(X, dim, n, /*axis=*/0, /*target=*/0.0, tol)) {
			std::printf("FAIL: 'fixed' node %d not on x=0 (X = %.3e, %.3e)\n",
				n, X(dim * n + 0), X(dim * n + 1));
			return EXIT_FAILURE;
		}
	}

	// --- "loaded" lies on x = 48 ------------------------------------------
	for (int n : mesh.nodeSet("loaded")) {
		if (!nodeOnLine(X, dim, n, /*axis=*/0, /*target=*/48.0, tol)) {
			std::printf("FAIL: 'loaded' node %d not on x=48 (X = %.3e, %.3e)\n",
				n, X(dim * n + 0), X(dim * n + 1));
			return EXIT_FAILURE;
		}
	}

	// --- "body" must contain every mesh node ------------------------------
	if ((long long)mesh.nodeSet("body").size() != mesh.numNodes()) {
		std::printf("FAIL: 'body' covers %zu nodes, mesh has %lld\n",
			mesh.nodeSet("body").size(), (long long)mesh.numNodes());
		return EXIT_FAILURE;
	}

	// --- Each "loaded" facet has a parent Quad4 with both endpoints -------
	const auto& facets = mesh.facetSet("loaded");
	if (facets.empty()) {
		std::printf("FAIL: 'loaded' facet set is empty\n");
		return EXIT_FAILURE;
	}
	const auto& elems = mesh.elements();
	for (const auto& f : facets) {
		if (f.elemId < 0 || f.elemId >= (int)elems.size()) {
			std::printf("FAIL: facet refers to invalid elemId=%d\n", f.elemId);
			return EXIT_FAILURE;
		}
		if (f.localFaceId < 0 || f.localFaceId >= 4) {
			std::printf("FAIL: facet has bad localFaceId=%d\n", f.localFaceId);
			return EXIT_FAILURE;
		}
		// Parent Quad4 must have all its nodes on x=48 for the local edge
		// determined by f.localFaceId. Edge endpoints in Quad4:
		//   {0,1},{1,2},{2,3},{3,0}
		const std::vector<int>& parentNodes = elems[f.elemId]->nodeIds();
		static const int kEdges[4][2] = { {0,1},{1,2},{2,3},{3,0} };
		const int n0 = parentNodes[kEdges[f.localFaceId][0]];
		const int n1 = parentNodes[kEdges[f.localFaceId][1]];
		if (!nodeOnLine(X, dim, n0, 0, 48.0, tol)
				|| !nodeOnLine(X, dim, n1, 0, 48.0, tol)) {
			std::printf("FAIL: 'loaded' facet (elem=%d, face=%d) endpoints "
				"not both on x=48: n0=%d (%.3e,%.3e), n1=%d (%.3e,%.3e)\n",
				f.elemId, f.localFaceId,
				n0, X(dim*n0+0), X(dim*n0+1),
				n1, X(dim*n1+0), X(dim*n1+1));
			return EXIT_FAILURE;
		}
	}

	std::printf("=== test_gmsh_reader ===\n");
	std::printf("  nodes              = %lld\n", (long long)mesh.numNodes());
	std::printf("  elements           = %lld\n", (long long)mesh.numElements());
	std::printf("  |fixed|  nodes     = %zu\n", mesh.nodeSet("fixed").size());
	std::printf("  |loaded| nodes     = %zu\n", mesh.nodeSet("loaded").size());
	std::printf("  |body|   nodes     = %zu\n", mesh.nodeSet("body").size());
	std::printf("  |fixed|  facets    = %zu\n", mesh.facetSet("fixed").size());
	std::printf("  |loaded| facets    = %zu\n", mesh.facetSet("loaded").size());
	std::printf("PASS\n");
	return EXIT_SUCCESS;
}
