// Diagnostic sweep: how does the beam tip reaction depend on Ny, the
// number of elements through the thickness, for each integration scheme?
// A monotone drop of the full-integration reaction toward the
// reduced+stab reaction as Ny grows is the signature of shear locking;
// agreement at large Ny is the continuum limit.
//
// Not registered as a ctest — produces only a printed table. Run it
// directly: ./sweep_ny

#include <cmath>
#include <cstdio>
#include <memory>
#include <utility>
#include <vector>

#include "beam_common.h"

namespace {

struct SweepResult {
	double tipFy = 0.0;
	bool   finite = true;
};

// Bare-bones simulation: same elements / material / BCs as the beam tests
// but without any VTK output, so the sweep runs at full speed.
SweepResult runOnce(int ny, const Quadrature& quad, double hourglassStiffness)
{
	beam::Geometry g;  g.ny = ny;
	beam::Material mat;
	beam::Loading  load;

	auto material = std::make_shared<NeoHookean>(mat.mu, mat.k);
	VectorXd X0 = beam::buildReferenceCoords(g);
	auto elems  = beam::buildElements(g, quad, hourglassStiffness);
	Mesh mesh(/*dim=*/2, X0, std::move(elems), material, mat.rho);
	BoundaryConditions bcs = beam::buildPointLoadBCs(g, load);

	TimeStepping ts;
	ts.dt = load.dt;
	ts.tEnd = load.tEnd;
	// No observers attached → no VTK output.

	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);
	solver.run();

	SweepResult r;
	r.tipFy = beam::computeTipReactionY(assembler, mesh, g);
	const VectorXd& u = mesh.u();
	for (int i = 0; i < u.size(); ++i) {
		if (!std::isfinite(u(i))) { r.finite = false; break; }
	}
	return r;
}

} // namespace

int main()
{
	beam::Material mat;
	const double kHg = 0.2 * mat.mu;

	std::printf("=== beam tip reaction sweep over Ny ===\n");
	std::printf("  mat    mu=%.3e  k=%.3e  rho=%.3e  (k/mu = %.2f)\n",
		mat.mu, mat.k, mat.rho, mat.k / mat.mu);
	std::printf("  stab   kHg = 0.2 * mu = %.3e\n", kHg);
	std::printf("\n");
	std::printf("%4s  %14s  %14s  %10s\n",
		"Ny", "Full Fy", "Stab Fy", "(F-S)/|S|");
	std::printf("%4s  %14s  %14s  %10s\n",
		"----", "--------------", "--------------", "----------");

	for (int ny : {1, 2, 4, 8}) {
		SweepResult rFull = runOnce(ny, quadratureQuad2x2(), 0.0);
		SweepResult rStab = runOnce(ny, quadratureQuad1Pt(), kHg);
		double diff = (rFull.tipFy - rStab.tipFy) / std::abs(rStab.tipFy);
		std::printf("%4d  %14.6e  %14.6e  %9.2f%%\n",
			ny, rFull.tipFy, rStab.tipFy, 100.0 * diff);
		if (!rFull.finite) std::printf("       (full NaN)\n");
		if (!rStab.finite) std::printf("       (stab NaN)\n");
	}
	return 0;
}
