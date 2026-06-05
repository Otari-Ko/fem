// Cantilever beam bending 3D — full (2x2x2) integration.
//
// Baseline against which the two reduced-integration 3D runs are
// compared. Hex8 with 2x2x2 Gauss-Legendre quadrature is rank-sufficient:
// no hourglass modes exist, so no stabilization is needed. Expected
// signature in the VTK output: smooth bending, no zigzag.

#include <cstdio>
#include <cstdlib>

#include "beam_common.h"

int main()
{
	beam3d::Geometry geom;
	beam3d::Material mat;
	beam3d::Loading  load;

	std::printf("=== test_beam_full_integration_3d (Hex8 2x2x2, no hourglass) ===\n");
	std::printf("  beam   L=%.1f  H=%.1f  W=%.1f  mesh %dx%dx%d\n",
		geom.length, geom.height, geom.width, geom.nx, geom.ny, geom.nz);
	std::printf("  mat    mu=%.3e  k=%.3e  rho=%.3e\n",
		mat.mu, mat.k, mat.rho);
	std::printf("  load   top-right edge u_y half-cosine 0 -> %.3f over %.2fs\n",
		load.deltaTip, load.tEnd);

	Quadrature quad = quadratureHex2x2x2();
	beam3d::RunResult r = beam3d::runBeam(
		"full-integration-3d",
		"beam_3d_full_integration",
		quad,
		/*hourglassStiffness=*/0.0,
		beam3d::buildEdgeLoadBCs(geom, load),
		geom, mat, load);

	if (!r.simulationFinite) {
		std::printf("FAIL: simulation produced non-finite values\n");
		return EXIT_FAILURE;
	}
	std::printf("PASS — see output/beam_3d_full_integration/ for ParaView\n");
	return EXIT_SUCCESS;
}
