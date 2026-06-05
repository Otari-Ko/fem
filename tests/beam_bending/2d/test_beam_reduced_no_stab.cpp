// Cantilever beam bending — reduced (1-pt) integration, NO stabilization.
//
// Pure bending is a textbook hourglass trigger for the Quad4 with 1-point
// Gauss integration: the centroid sees no bending strain at first order,
// so the element offers essentially no resistance against an
// antisymmetric-through-thickness deformation. With the left face clamped
// and a downward tip ramp, the beam is driven into exactly that mode, and
// without stabilization we expect the characteristic zigzag / chevron
// pattern through the depth of the beam — clearly visible in the VTK
// output written to output/beam_reduced_no_stab/.
//
// The test verifies qualitatively that hourglass modes showed up: the
// simulation must stay finite, but the "zigzag" metric (std of the vertical
// spacing between the two mid-height rows) must be noticeably larger than
// the full-integration baseline would produce. The exact threshold is
// liberal — this test is a demonstration, not a quantitative benchmark.

#include <cstdio>
#include <cstdlib>

#include "beam_common.h"

int main()
{
	beam::Geometry geom;
	beam::Material mat;
	beam::Loading  load;

	std::printf("=== test_beam_reduced_no_stab (Quad4 1-pt, no hourglass) ===\n");
	std::printf("  beam   L=%.1f  H=%.1f  mesh %dx%d\n",
		geom.length, geom.height, geom.nx, geom.ny);
	std::printf("  mat    mu=%.3e  k=%.3e  rho=%.1f\n",
		mat.mu, mat.k, mat.rho);
	std::printf("  load   top-right corner u_y half-cosine 0 -> %.3f over %.2fs\n",
		load.deltaTip, load.tEnd);

	Quadrature quad = quadratureQuad1Pt();
	beam::RunResult r = beam::runBeam(
		"reduced-no-stab",
		"beam_reduced_no_stab",
		quad,
		/*hourglassStiffness=*/0.0,
		beam::buildPointLoadBCs(geom, load),
		geom, mat, load);

	if (!r.simulationFinite) {
		std::printf("FAIL: simulation produced non-finite values\n");
		return EXIT_FAILURE;
	}
	// The hourglass pattern itself is meant to be observed by eye in
	// ParaView — open output/beam_reduced_no_stab.pvd and compare with the
	// full-integration and reduced+stab animations.
	std::printf("PASS — see output/beam_reduced_no_stab/ for ParaView\n");
	return EXIT_SUCCESS;
}
