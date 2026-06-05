// Cantilever beam bending — full (2x2) integration.
//
// Baseline against which the two reduced-integration runs are compared.
// A Quad4 with 2x2 Gauss-Legendre quadrature is rank-sufficient: no
// hourglass modes exist, so no stabilization is needed. This run should
// produce smooth bending and a well-defined tip reaction.

#include <cstdio>
#include <cstdlib>

#include "beam_common.h"

int main()
{
	beam::Geometry geom;
	beam::Material mat;
	beam::Loading  load;

	std::printf("=== test_beam_full_integration (Quad4 2x2, no hourglass) ===\n");
	std::printf("  beam   L=%.1f  H=%.1f  mesh %dx%d\n",
		geom.length, geom.height, geom.nx, geom.ny);
	std::printf("  mat    mu=%.3e  k=%.3e  rho=%.1f\n",
		mat.mu, mat.k, mat.rho);
	std::printf("  load   top-right corner u_y half-cosine 0 -> %.3f over %.2fs\n",
		load.deltaTip, load.tEnd);

	Quadrature quad = quadratureQuad2x2();
	beam::RunResult r = beam::runBeam(
		"full-integration",
		"beam_full_integration",
		quad,
		/*hourglassStiffness=*/0.0,
		beam::buildPointLoadBCs(geom, load),
		geom, mat, load);

	if (!r.simulationFinite) {
		std::printf("FAIL: simulation produced non-finite values\n");
		return EXIT_FAILURE;
	}
	// Quantitative comparison is left to visual inspection of the VTK
	// series in ParaView — open output/beam_full_integration.pvd to see
	// the deformed shape and compare with the other two variants.
	std::printf("PASS — see output/beam_full_integration/ for ParaView\n");
	return EXIT_SUCCESS;
}
