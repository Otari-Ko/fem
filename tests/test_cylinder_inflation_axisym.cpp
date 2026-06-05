// Iter 3 step 8 — axisymmetric pressure load on a thick-walled cylinder
// (Lame solution).
//
// A cylindrical sector r in [a, b], z in [0, h], discretized in the (r, z)
// meridional plane as a strip of Nr Quad4 elements (axisymmetric mode,
// 2x2 full integration). The bottom and top z-DOFs are fixed (axial
// constraint) so the response matches plane-strain Lame:
//
//     u_r(r) = ((1+nu)/E) * [(1-2 nu) A r + B / r]
//     A = a^2 p / (b^2 - a^2)
//     B = a^2 b^2 p / (b^2 - a^2)
//
// Linearized Young's modulus and Poisson ratio of the iso-vol NeoHookean:
//   E  = 9 K G / (3 K + G)
//   nu = (3 K - 2 G) / (2 (3 K + G))
//
// What the test exercises:
//   * Quad4::makeSurfaceElement returns a Line2SurfaceAxisym when the
//     element is in ProblemType::Axisymmetric mode.
//   * Line2SurfaceAxisym integrates with the 2*pi * x_1 axisymmetric
//     factor that matches the volume element's 2*pi * X_1 weighting,
//     so f_int and f_ext are dimensionally consistent for axisymmetric.
//   * The full pipeline: BoundarySpec(PressureBc on inner wall) ->
//     compileBoundarySpec -> Assembler::assembleExternalForce ->
//     ExplicitCDSolver f_net = fExt - fInt -> dynamic relaxation.
//
// Acceptance: time-averaged radial displacement at the inner and outer
// walls over the last quarter of the simulation matches the linearized
// Lame analytical to within 30 %. The relaxed tolerance reflects two
// effects: (a) Nr = 10 finite-element discretization error on a 1/r
// strain field is ~5 %, and (b) the undamped ramp-and-hold leaves a
// residual oscillation around the static equilibrium. Sign and order-
// of-magnitude is the load-bearing check; the cylinder is the most
// complex axisymmetric scenario the codebase exercises.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <numbers>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "bc/amplitude_curve.h"
#include "solver/step_observer.h"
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

} // namespace

int main()
{
	std::printf("=== test_cylinder_inflation_axisym ===\n");
	Failures f;

	// --- Geometry ---------------------------------------------------------
	const double a   = 1.0;
	const double b   = 2.0;
	const double h_z = 0.5;
	const int    Nr  = 10;
	const int    Nz  = 1;

	// --- Material ---------------------------------------------------------
	const double G   = 3.846e5;
	const double K   = 8.333e5;
	const double rho = 1000.0;
	// Linearized E and nu (these come out to E=1e6, nu=0.3 for the chosen
	// G, K).
	const double E   = 9.0 * K * G / (3.0 * K + G);
	const double nu  = (3.0 * K - 2.0 * G) / (2.0 * (3.0 * K + G));
	std::printf("  Linearized: E = %.4e, nu = %.4f\n", E, nu);

	// --- Pressure ---------------------------------------------------------
	const double pTarget = 1.0e3;     // small relative to E (~ 0.1 %)

	// --- Lame analytical --------------------------------------------------
	const double bma2 = b * b - a * a;
	const double A    = (a * a) * pTarget / bma2;
	const double B    = (a * a) * (b * b) * pTarget / bma2;
	auto uRAnalytical = [&](double r) {
		return ((1.0 + nu) / E) * ((1.0 - 2.0 * nu) * A * r + B / r);
	};
	const double uRa_an = uRAnalytical(a);
	const double uRb_an = uRAnalytical(b);
	std::printf("  Lame u_r(a=%.1f) = %.4e m\n", a, uRa_an);
	std::printf("  Lame u_r(b=%.1f) = %.4e m\n", b, uRb_an);

	// --- Mesh build -------------------------------------------------------
	const int nodesPerRow = Nr + 1;
	const int numNodes    = nodesPerRow * (Nz + 1);
	const double dr = (b - a) / Nr;
	const double dz = h_z / Nz;

	VectorXd X0(2 * numNodes);
	for (int j = 0; j <= Nz; ++j) {
		for (int i = 0; i <= Nr; ++i) {
			int n = j * nodesPerRow + i;
			X0(2 * n + 0) = a + i * dr;     // r
			X0(2 * n + 1) = j * dz;         // z
		}
	}

	// 2x2 full quadrature for axisymmetric. Reduced integration on
	// axisymmetric Quad4 needs a finely-tuned hourglass stiffness in (r, z);
	// full integration is the simpler baseline for a verification test.
	std::vector<std::unique_ptr<Element>> elements;
	const Quadrature volQuad = quadratureQuad2x2();
	auto material = std::make_shared<NeoHookean>(G, K);
	for (int j = 0; j < Nz; ++j) {
		for (int i = 0; i < Nr; ++i) {
			std::array<int, 4> ids{
				j * nodesPerRow + i,
				j * nodesPerRow + i + 1,
				(j + 1) * nodesPerRow + i + 1,
				(j + 1) * nodesPerRow + i,
			};
			elements.push_back(std::make_unique<Quad4>(
				ids, volQuad, ProblemType::Axisymmetric, 0.0));
		}
	}
	Mesh mesh(/*dim=*/2, X0, std::move(elements), material, rho);

	// Facet set: inner wall (r = a) — for every element in column i = 0,
	// local face 3 is the xi = -1 edge connecting (i=0, j+1) -> (i=0, j),
	// outward = -r in the reference configuration (inward = +r, i.e. INTO
	// the cylinder material -> internal pressure pushes outward as expected).
	std::vector<Facet> innerFacets;
	for (int j = 0; j < Nz; ++j) {
		innerFacets.push_back({j * Nr + 0, /*localFaceId=*/3});
	}
	mesh.addFacetSet("inner", std::move(innerFacets));

	// Constraint: bottom z (j = 0) and top z (j = Nz) — fix z component.
	std::vector<int> zMin, zMax;
	for (int i = 0; i <= Nr; ++i) {
		zMin.push_back(0 * nodesPerRow + i);
		zMax.push_back(Nz * nodesPerRow + i);
	}
	mesh.addNodeSet("zMin", std::move(zMin));
	mesh.addNodeSet("zMax", std::move(zMax));

	// --- Time stepping ----------------------------------------------------
	const double M    = K + 4.0 * G / 3.0;             // P-wave modulus
	const double cL   = std::sqrt(M / rho);
	const double dt   = 0.4 * dr / cL;                 // CFL on smallest h
	// Crude radial breathing period: T ~ 2 pi sqrt(rho L^2 / M) with
	// L = b - a (wall thickness). This is the pacing mode of the system.
	const double T_nat = 2.0 * std::numbers::pi
		* std::sqrt(rho * (b - a) * (b - a) / M);
	const double tRamp = 5.0 * T_nat;
	const double tHold = 5.0 * T_nat;
	const double tEnd  = tRamp + tHold;
	const int    nSteps = static_cast<int>(std::ceil(tEnd / dt));
	std::printf("  CFL dt = %.3e, T_nat = %.3e, tEnd = %.3e (%d steps)\n",
		dt, T_nat, tEnd, nSteps);

	// --- BC spec ----------------------------------------------------------
	BoundarySpec spec;
	spec.amplitudes.emplace("ramp",
		std::make_unique<RampAmplitude>(0.0, tRamp, 0.0, 1.0));
	{
		DirichletBc d;
		d.groupName = "zMin";
		d.fixed = {false, true, false};
		spec.dirichlet.push_back(d);

		d.groupName = "zMax";
		spec.dirichlet.push_back(d);
	}
	{
		PressureBc p;
		p.groupName = "inner";
		p.baseValue = pTarget;
		p.amplitudeName = "ramp";
		spec.pressure.push_back(p);
	}

	BoundaryConditions bcs = compileBoundarySpec(spec, mesh);
	std::printf("  pressure loads: %zu (= Nz)\n", bcs.pressureLoads.size());
	check(f, "compileBoundarySpec emits Nz inner-wall loads",
		static_cast<int>(bcs.pressureLoads.size()) == Nz);

	// --- Solver run -------------------------------------------------------
	TimeStepping ts;
	ts.dt = dt;
	ts.tEnd = tEnd;

	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

	// Sample u_r at the inner and outer walls over the last quarter.
	std::vector<double> innerSamples, outerSamples;
	innerSamples.reserve(nSteps / 4 + 4);
	outerSamples.reserve(nSteps / 4 + 4);
	const int sampleStart = (3 * nSteps) / 4;
	solver.addObserver(std::make_shared<LambdaObserver>(
		[&](int step, double /*t*/, const StepContext& ctx) {
			if (step >= sampleStart) {
				const VectorXd& u = ctx.mesh.u();
				double sumInner = 0.0;
				double sumOuter = 0.0;
				for (int j = 0; j <= Nz; ++j) {
					int innerNode = j * nodesPerRow + 0;
					int outerNode = j * nodesPerRow + Nr;
					sumInner += u(2 * innerNode + 0);
					sumOuter += u(2 * outerNode + 0);
				}
				innerSamples.push_back(sumInner / (Nz + 1));
				outerSamples.push_back(sumOuter / (Nz + 1));
			}
		}));

	solver.run();

	// --- Compare with Lame -----------------------------------------------
	auto mean = [](const std::vector<double>& v) {
		double s = 0.0;
		for (double x : v) s += x;
		return s / static_cast<double>(v.size());
	};
	const double uRa_sim = mean(innerSamples);
	const double uRb_sim = mean(outerSamples);
	std::printf("\nResults (averaged over last quarter):\n");
	std::printf("  u_r(a) sim   = %.4e   (Lame %.4e, rel err %.2f %%)\n",
		uRa_sim, uRa_an, 100.0 * std::abs(uRa_sim - uRa_an) / std::abs(uRa_an));
	std::printf("  u_r(b) sim   = %.4e   (Lame %.4e, rel err %.2f %%)\n",
		uRb_sim, uRb_an, 100.0 * std::abs(uRb_sim - uRb_an) / std::abs(uRb_an));

	check(f, "u_r(a) has correct sign (positive — inflation)", uRa_sim > 0.0);
	check(f, "u_r(b) has correct sign (positive — inflation)", uRb_sim > 0.0);

	const double tolRel = 0.30;
	const double errA = std::abs(uRa_sim - uRa_an) / std::abs(uRa_an);
	const double errB = std::abs(uRb_sim - uRb_an) / std::abs(uRb_an);
	check(f, "u_r(a) within 30 % of Lame", errA < tolRel);
	check(f, "u_r(b) within 30 % of Lame", errB < tolRel);

	// Aspect-ratio sanity: u_r(a) / u_r(b) is geometry-only, independent of p.
	// Lame ratio:
	const double ratioAn = uRa_an / uRb_an;
	const double ratioSim = uRa_sim / uRb_sim;
	std::printf("  ratio u(a)/u(b): sim = %.3f, Lame = %.3f\n",
		ratioSim, ratioAn);
	check(f, "ratio u(a)/u(b) within 15 % of Lame",
		std::abs(ratioSim - ratioAn) / std::abs(ratioAn) < 0.15);

	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
