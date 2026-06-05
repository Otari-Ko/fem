// Iter 3 step 7 — end-to-end pressure-BC pipeline on a single Quad4
// (plane strain, NeoHookean iso-vol). Three successive checks of the new
// code path that are *strict at the unit level*, plus a loose dynamic
// integration check that the solver actually consumes f_ext = fExt:
//
//   (1) compileBoundarySpec turns one PressureBc + facet set into one
//       PressureLoad whose SurfaceElement carries the correct global node
//       ids and outward orientation.
//
//   (2) Assembler::assembleExternalForce at u = 0 gives the analytical
//       follower force on the right edge:
//           outward(edge 1) = +x,  L = 1
//           total f = -p * L * x_hat  =>  -p split equally between the two
//                                          edge nodes.
//       Components on other DOFs are exactly zero. The amplitude closure is
//       validated by querying at a later t.
//
//   (3) End-to-end through ExplicitCDSolver: with the geometry confined
//       laterally (top edge y-fixed), a ramped-then-held pressure load
//       drives the right edge into compression. Plane-strain laterally-
//       confined small-strain analytical:
//           eps_xx = -p / M       where M = K + 4 G / 3   (P-wave modulus)
//       The undamped 1-element oscillator wraps a steady oscillation
//       around the static solution with amplitude ~ sigma_max / 2; we
//       average u_x over the last quarter of the simulation (several
//       natural periods) and accept a 20% deviation from the linearized
//       answer. Sign and order-of-magnitude is the load-bearing check
//       here — the cylinder-inflation test (step 8) does the strict
//       quantitative verification.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <numbers>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "solver/step_observer.h"
#include "bc/amplitude_curve.h"
#include "bc/boundary_spec.h"
#include "bc/compile_bcs.h"
#include "core/types.h"
#include "element/quad4.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

namespace {

struct Failures { int count = 0; };

void check(Failures& f, const char* name, bool ok) {
	if (ok) std::printf("  ok:   %s\n", name);
	else { std::printf("  FAIL: %s\n", name); ++f.count; }
}

void checkClose(Failures& f, const char* name,
	double got, double expected, double tol)
{
	double err = std::abs(got - expected);
	if (err <= tol) {
		std::printf("  ok:   %-55s got % .6e (tol %.1e)\n", name, got, tol);
	} else {
		std::printf("  FAIL: %-55s got % .6e, expected % .6e (err %.2e > tol %.1e)\n",
			name, got, expected, err, tol);
		++f.count;
	}
}

// Build a single-Quad4 unit-square mesh with a "right" facet set covering
// the edge xi=+1 (local face id 1 in Quad4::EDGE_NODES — nodes (1, 2)).
std::unique_ptr<Mesh> buildUnitMesh(double mu, double k, double rho)
{
	VectorXd X0(8);
	X0 << 0, 0,
	      1, 0,
	      1, 1,
	      0, 1;

	std::vector<std::unique_ptr<Element>> elements;
	const double kHg = 0.01 * mu;
	elements.push_back(std::make_unique<Quad4>(
		std::array<int, 4>{0, 1, 2, 3},
		quadratureQuad1Pt(),
		ProblemType::PlaneStrain, kHg));

	auto material = std::make_shared<NeoHookean>(mu, k);
	auto mesh = std::make_unique<Mesh>(
		/*dim=*/2, X0, std::move(elements), material, rho);

	// Named groups for the BC spec compiler to look up. The edge facet for
	// edge 1 (xi=+1, nodes 1->2) on element 0:
	mesh->addFacetSet("right", { Facet{0, 1} });
	// Left edge nodes (x-fix), bottom edge nodes (y-fix), top edge nodes
	// (y-fix for lateral confinement):
	mesh->addNodeSet("left",       std::vector<int>{0, 3});
	mesh->addNodeSet("bottom",     std::vector<int>{0, 1});
	mesh->addNodeSet("topConfine", std::vector<int>{2, 3});
	return mesh;
}

} // namespace

int main()
{
	std::printf("=== test_pressure_quad4_face ===\n");
	Failures f;

	// Material and density. NeoHookean iso-vol; the (G, K) pair below
	// corresponds to E = 1e6 Pa, nu = 0.3.
	const double G   = 3.846e5;
	const double K   = 8.333e5;
	const double rho = 1000.0;
	const double M   = K + 4.0 * G / 3.0;            // P-wave modulus

	// Pressure target (small enough that linearized strain << 1):
	const double pTarget = 1.0e3;
	const double epsXxAnalytical = -pTarget / M;     // ~ -0.78e-3, well below 1%

	// =====================================================================
	// (1) compileBoundarySpec produces one PressureLoad with the right ids
	// =====================================================================
	{
		auto mesh = buildUnitMesh(G, K, rho);

		BoundarySpec spec;
		PressureBc p;
		p.groupName = "right";
		p.baseValue = 1.0;
		spec.pressure.push_back(p);

		BoundaryConditions bcs = compileBoundarySpec(spec, *mesh);

		check(f, "(1) one PressureLoad emitted", bcs.pressureLoads.size() == 1);
		const auto& load = bcs.pressureLoads.front();
		check(f, "(1) surface owns 2 nodes (Line2)", load.surface->numNodes() == 2);
		check(f, "(1) surface spaceDim = 2",         load.surface->spaceDim() == 2);
		const auto& nIds = load.surface->nodeIds();
		check(f, "(1) node ids = {1, 2} (EDGE_NODES[1])",
			nIds.size() == 2 && nIds[0] == 1 && nIds[1] == 2);
	}

	// =====================================================================
	// (2) assembleExternalForce at u = 0 gives the analytical force vector
	// =====================================================================
	{
		auto mesh = buildUnitMesh(G, K, rho);

		BoundarySpec spec;
		spec.amplitudes.emplace("ramp",
			std::make_unique<RampAmplitude>(0.0, 1.0, 0.0, 2.0));

		PressureBc p;
		p.groupName = "right";
		p.baseValue = pTarget;
		p.amplitudeName = "ramp";
		spec.pressure.push_back(p);

		BoundaryConditions bcs = compileBoundarySpec(spec, *mesh);

		SerialAssembler asmb;
		VectorXd fExt;

		// At t = 0 the ramp value is 0 -> fExt should be exactly zero.
		asmb.assembleExternalForce(*mesh, 0.0, bcs.pressureLoads, fExt);
		std::printf("\n(2a) t = 0 (ramp = 0):\n");
		check(f, "(2a) fExt all zero", fExt.cwiseAbs().maxCoeff() == 0.0);

		// At t = 0.5 the ramp is at 1 -> p_eff = pTarget. Edge length L = 1,
		// outward = +x, total force on edge = -p_eff * L * (1, 0) = (-pTarget, 0).
		// Equally split between nodes 1 and 2.
		asmb.assembleExternalForce(*mesh, 0.5, bcs.pressureLoads, fExt);
		std::printf("\n(2b) t = 0.5 (ramp = 1, p_eff = %.1f):\n", pTarget);
		const double half = -0.5 * pTarget;
		// node 0 (dofs 0, 1): zero
		checkClose(f, "(2b) fExt(0) = 0",   fExt(0), 0.0,  1e-9);
		checkClose(f, "(2b) fExt(1) = 0",   fExt(1), 0.0,  1e-9);
		// node 1 (dofs 2, 3): x = -p*L/2, y = 0
		checkClose(f, "(2b) fExt(2) = -p/2",fExt(2), half, 1e-9);
		checkClose(f, "(2b) fExt(3) = 0",   fExt(3), 0.0,  1e-9);
		// node 2 (dofs 4, 5): x = -p*L/2, y = 0
		checkClose(f, "(2b) fExt(4) = -p/2",fExt(4), half, 1e-9);
		checkClose(f, "(2b) fExt(5) = 0",   fExt(5), 0.0,  1e-9);
		// node 3 (dofs 6, 7): zero
		checkClose(f, "(2b) fExt(6) = 0",   fExt(6), 0.0,  1e-9);
		checkClose(f, "(2b) fExt(7) = 0",   fExt(7), 0.0,  1e-9);

		// At t = 0.75 ramp = 1.5 -> p_eff = 1.5 * pTarget.
		VectorXd fExt2;
		asmb.assembleExternalForce(*mesh, 0.75, bcs.pressureLoads, fExt2);
		std::printf("\n(2c) t = 0.75 (ramp = 1.5):\n");
		check(f, "(2c) fExt scales 1.5x with amplitude",
			std::abs(fExt2(2) - 1.5 * fExt(2)) < 1e-9);
	}

	// =====================================================================
	// (3) End-to-end through ExplicitCDSolver: undamped ramp-and-hold,
	//     time-average of u_x(right edge) over the last quarter must
	//     match the linearized P-wave strain within ~20 %.
	// =====================================================================
	{
		auto mesh = buildUnitMesh(G, K, rho);

		// Time stepping: CFL on the P-wave speed (the lateral confinement
		// makes the relevant wave the longitudinal one). dt = 0.5 * h / c_L
		// with a safety factor of 0.5 already inside the formula.
		const double cL    = std::sqrt(M / rho);
		const double dt    = 0.4 / cL;        // h = 1.0
		const double T_nat = 2.0 * std::numbers::pi
			* std::sqrt(rho * 1.0 / M);  // crude
		const double tRamp = 5.0 * T_nat;     // slow ramp -> excite less ringing
		const double tHold = 5.0 * T_nat;     // hold long enough to average over
		const double tEnd  = tRamp + tHold;
		const int    nSteps = static_cast<int>(std::ceil(tEnd / dt));

		BoundarySpec spec;
		spec.amplitudes.emplace("smoothRamp",
			std::make_unique<RampAmplitude>(0.0, tRamp, 0.0, 1.0));

		// Lateral / longitudinal kinematic constraints.
		DirichletBc dLeft;
		dLeft.groupName = "left";
		dLeft.fixed = {true, false, false};
		spec.dirichlet.push_back(dLeft);

		DirichletBc dBottom;
		dBottom.groupName = "bottom";
		dBottom.fixed = {false, true, false};
		spec.dirichlet.push_back(dBottom);

		DirichletBc dTop;       // lateral confinement -> P-wave modulus
		dTop.groupName = "topConfine";
		dTop.fixed = {false, true, false};
		spec.dirichlet.push_back(dTop);

		// Pressure on the right edge.
		PressureBc p;
		p.groupName = "right";
		p.baseValue = pTarget;
		p.amplitudeName = "smoothRamp";
		spec.pressure.push_back(p);

		BoundaryConditions bcs = compileBoundarySpec(spec, *mesh);

		TimeStepping ts;
		ts.dt = dt;
		ts.tEnd = tEnd;

		SerialAssembler assembler;
		ExplicitCDSolver solver(*mesh, assembler, std::move(bcs), ts);

		// Sample u_x on the right edge over the last quarter of the run.
		std::vector<double> samplesUx;
		samplesUx.reserve(nSteps / 4 + 4);
		const int sampleStart = (3 * nSteps) / 4;
		solver.addObserver(std::make_shared<LambdaObserver>(
			[&](int step, double /*t*/, const StepContext& ctx) {
				if (step >= sampleStart) {
					const VectorXd& u = ctx.mesh.u();
					double uxMean = 0.5 * (u(2) + u(4));
					samplesUx.push_back(uxMean);
				}
			}));

		solver.run();

		// Mean strain over the sampling window. eps_xx ≈ u_x(right) / L (L=1).
		double sum = 0.0;
		for (double s : samplesUx) sum += s;
		const double uxMean = sum / static_cast<double>(samplesUx.size());
		const double epsXxSim = uxMean / 1.0;

		std::printf("\n(3) End-to-end dynamic test:\n");
		std::printf("  pTarget        = %.3e Pa\n", pTarget);
		std::printf("  M = K + 4G/3   = %.3e Pa\n", M);
		std::printf("  eps_xx (lin.)  = %.3e\n",    epsXxAnalytical);
		std::printf("  eps_xx (sim)   = %.3e  (%zu samples)\n",
			epsXxSim, samplesUx.size());

		// Check sign: pressure pushes inward -> compressive strain.
		check(f, "(3) eps_xx_sim has correct sign (negative)", epsXxSim < 0.0);

		// Check magnitude: within 20% of the linearized prediction.
		const double relErr = std::abs(epsXxSim - epsXxAnalytical)
			/ std::abs(epsXxAnalytical);
		std::printf("  rel. error     = %.2f %%\n", 100.0 * relErr);
		check(f, "(3) eps_xx_sim within 20 % of linearized P-wave strain",
			relErr < 0.20);
	}

	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
