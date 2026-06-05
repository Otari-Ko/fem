// Cantilever beam bending 3D — reduced (1-pt) integration WITH
// Ganzenmueller hourglass stabilization. Same stiffness scale as the 2D
// counterpart (kHg = 0.2 * mu).

#include <cstdio>
#include <cstdlib>

#include "beam_common.h"

int main()
{
	beam3d::Geometry geom;
	beam3d::Material mat;
	beam3d::Loading  load;

	const double kHg = 0.1 * mat.mu;

	std::printf("=== test_beam_reduced_with_stab_3d (Hex8 1-pt + hourglass) ===\n");
	std::printf("  beam   L=%.1f  H=%.1f  W=%.1f  mesh %dx%dx%d\n",
		geom.length, geom.height, geom.width, geom.nx, geom.ny, geom.nz);
	std::printf("  mat    mu=%.3e  k=%.3e  rho=%.3e\n",
		mat.mu, mat.k, mat.rho);
	std::printf("  stab   kHg = 0.2 * mu = %.3e\n", kHg);
	std::printf("  load   top-right edge u_y half-cosine 0 -> %.3f over %.2fs\n",
		load.deltaTip, load.tEnd);

	Quadrature quad = quadratureHex1Pt();
	beam3d::RunResult r = beam3d::runBeam(
		"reduced-with-stab-3d",
		"beam_3d_reduced_with_stab",
		quad,
		kHg,
		beam3d::buildEdgeLoadBCs(geom, load),
		geom, mat, load);

	if (!r.simulationFinite) {
		std::printf("FAIL: simulation produced non-finite values\n");
		return EXIT_FAILURE;
	}
	if (r.tipReactionY >= 0.0) {
		std::printf("FAIL: expected negative tip y-reaction (restoring), got %.3e\n",
			r.tipReactionY);
		return EXIT_FAILURE;
	}
	std::printf("PASS — see output/beam_3d_reduced_with_stab/ for ParaView\n");
	return EXIT_SUCCESS;
}
