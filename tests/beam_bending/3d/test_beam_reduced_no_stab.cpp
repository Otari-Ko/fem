// Cantilever beam bending 3D — reduced (1-pt) integration, NO
// stabilization. Full analogue of the 2D variant: hourglass is expected
// to develop visibly through both lateral dimensions.

#include <cstdio>
#include <cstdlib>

#include "beam_common.h"

int main()
{
	beam3d::Geometry geom;
	beam3d::Material mat;
	beam3d::Loading  load;

	std::printf("=== test_beam_reduced_no_stab_3d (Hex8 1-pt, no hourglass) ===\n");
	std::printf("  beam   L=%.1f  H=%.1f  W=%.1f  mesh %dx%dx%d\n",
		geom.length, geom.height, geom.width, geom.nx, geom.ny, geom.nz);
	std::printf("  mat    mu=%.3e  k=%.3e  rho=%.3e\n",
		mat.mu, mat.k, mat.rho);
	std::printf("  load   top-right edge u_y half-cosine 0 -> %.3f over %.2fs\n",
		load.deltaTip, load.tEnd);

	Quadrature quad = quadratureHex1Pt();
	beam3d::RunResult r = beam3d::runBeam(
		"reduced-no-stab-3d",
		"beam_3d_reduced_no_stab",
		quad,
		/*hourglassStiffness=*/0.0,
		beam3d::buildEdgeLoadBCs(geom, load),
		geom, mat, load);

	if (!r.simulationFinite) {
		std::printf("FAIL: simulation produced non-finite values\n");
		return EXIT_FAILURE;
	}
	std::printf("PASS — see output/beam_3d_reduced_no_stab/ for ParaView\n");
	return EXIT_SUCCESS;
}
