// Iter 3 step 8 — same end-to-end pressure-BC sanity check as
// test_pressure_quad4_face.cpp, lifted to 3D Hex8 with FACE_NODES[3]
// (xi = +1, outward = +x). Lateral confinement on the four faces
// perpendicular to the loaded face turns the response into pure 3D
// uniaxial-confined compression, governed by the P-wave modulus
//
//     M = K + 4 G / 3
//
// in exactly the same way as the 2D plane-strain confined test, so the
// linearized analytical strain epsilon_xx = -p / M is identical.
//
// The four checks mirror the 2D test:
//
//   (1) compileBoundarySpec emits one PressureLoad whose Quad4Surface
//       carries the correct global node ids (FACE_NODES[3] = {1, 2, 6, 5}).
//
//   (2) Assembler::assembleExternalForce at u = 0 returns the analytical
//       follower force on the +x face:
//           outward = +x,  area = 1
//           total f = -p * A * x_hat -> equally split among 4 face nodes.
//
//   (3) Pressure scaling with the amplitude curve.
//
//   (4) End-to-end: ramp-and-hold ExplicitCDSolver run with lateral
//       confinement; time-averaged u_x of the loaded face over the last
//       quarter of the simulation matches the linear P-wave strain
//       within 20 %.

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
#include "element/hex8.h"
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
		std::printf("  ok:   %-55s got % .6e\n", name, got);
	} else {
		std::printf("  FAIL: %-55s got % .6e, expected % .6e (err %.2e > tol %.1e)\n",
			name, got, expected, err, tol);
		++f.count;
	}
}

// Unit cube [0,1]^3 with VTK Hex8 ordering. Face id 3 is xi=+1 (the +x
// face); FACE_NODES[3] = {1, 2, 6, 5}.
std::unique_ptr<Mesh> buildUnitCubeMesh(double mu, double k, double rho)
{
	VectorXd X0(24);
	X0 <<
		0, 0, 0,   1, 0, 0,   1, 1, 0,   0, 1, 0,
		0, 0, 1,   1, 0, 1,   1, 1, 1,   0, 1, 1;

	std::vector<std::unique_ptr<Element>> elements;
	const double kHg = 0.01 * mu;
	elements.push_back(std::make_unique<Hex8>(
		std::array<int, 8>{0, 1, 2, 3, 4, 5, 6, 7},
		quadratureHex1Pt(), kHg));

	auto material = std::make_shared<NeoHookean>(mu, k);
	auto mesh = std::make_unique<Mesh>(
		/*dim=*/3, X0, std::move(elements), material, rho);

	// Loaded face: x = +1 (Hex8::FACE_NODES[3] = {1, 2, 6, 5}).
	mesh->addFacetSet("right", { Facet{0, 3} });
	// Constraint groups for full lateral confinement.
	mesh->addNodeSet("xMin", std::vector<int>{0, 3, 7, 4});  // x = 0 face
	mesh->addNodeSet("yMin", std::vector<int>{0, 1, 5, 4});  // y = 0 face
	mesh->addNodeSet("yMax", std::vector<int>{2, 3, 7, 6});  // y = 1 face
	mesh->addNodeSet("zMin", std::vector<int>{0, 1, 2, 3});  // z = 0 face
	mesh->addNodeSet("zMax", std::vector<int>{4, 5, 6, 7});  // z = 1 face
	return mesh;
}

} // namespace

int main()
{
	std::printf("=== test_pressure_hex8_face ===\n");
	Failures f;

	const double G   = 3.846e5;
	const double K   = 8.333e5;
	const double rho = 1000.0;
	const double M   = K + 4.0 * G / 3.0;            // P-wave modulus

	const double pTarget = 1.0e3;
	const double epsXxAnalytical = -pTarget / M;

	// =====================================================================
	// (1) compileBoundarySpec emits one PressureLoad with the right ids
	// =====================================================================
	{
		auto mesh = buildUnitCubeMesh(G, K, rho);

		BoundarySpec spec;
		PressureBc p;
		p.groupName = "right";
		p.baseValue = 1.0;
		spec.pressure.push_back(p);

		BoundaryConditions bcs = compileBoundarySpec(spec, *mesh);

		check(f, "(1) one PressureLoad emitted", bcs.pressureLoads.size() == 1);
		const auto& load = bcs.pressureLoads.front();
		check(f, "(1) surface owns 4 nodes (Quad4Surface)", load.surface->numNodes() == 4);
		check(f, "(1) surface spaceDim = 3",                load.surface->spaceDim() == 3);
		const auto& nIds = load.surface->nodeIds();
		check(f, "(1) node ids = FACE_NODES[3] = {1, 2, 6, 5}",
			nIds.size() == 4 && nIds[0] == 1 && nIds[1] == 2
			&& nIds[2] == 6 && nIds[3] == 5);
	}

	// =====================================================================
	// (2)+(3) assembleExternalForce gives the analytical force vector
	// =====================================================================
	{
		auto mesh = buildUnitCubeMesh(G, K, rho);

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

		asmb.assembleExternalForce(*mesh, 0.0, bcs.pressureLoads, fExt);
		std::printf("\n(2a) t = 0 (ramp = 0):\n");
		check(f, "(2a) fExt all zero", fExt.cwiseAbs().maxCoeff() == 0.0);

		// At t = 0.5, ramp = 1 -> p_eff = pTarget. Outward = +x, A = 1.
		// Total f = -pTarget * 1 * (1, 0, 0); 4 face nodes equally split.
		asmb.assembleExternalForce(*mesh, 0.5, bcs.pressureLoads, fExt);
		std::printf("\n(2b) t = 0.5 (p_eff = %.1f):\n", pTarget);
		// face nodes: 1, 2, 6, 5 -> dofs 3..5, 6..8, 18..20, 15..17.
		const double quarter = -0.25 * pTarget;
		// Sum of f_x over face nodes = -pTarget; each gets -pTarget/4.
		checkClose(f, "(2b) f_x at node 1 = -p/4", fExt(3),  quarter, 1e-9);
		checkClose(f, "(2b) f_x at node 2 = -p/4", fExt(6),  quarter, 1e-9);
		checkClose(f, "(2b) f_x at node 6 = -p/4", fExt(18), quarter, 1e-9);
		checkClose(f, "(2b) f_x at node 5 = -p/4", fExt(15), quarter, 1e-9);
		// y- and z-components on the face must be zero (flat surface).
		checkClose(f, "(2b) f_y at face nodes zero",
			std::abs(fExt(4)) + std::abs(fExt(7))
			+ std::abs(fExt(19)) + std::abs(fExt(16)), 0.0, 1e-9);
		checkClose(f, "(2b) f_z at face nodes zero",
			std::abs(fExt(5)) + std::abs(fExt(8))
			+ std::abs(fExt(20)) + std::abs(fExt(17)), 0.0, 1e-9);
		// Off-face nodes (0, 3, 4, 7) get zero contribution.
		const double offFaceSum =
			fExt.head<3>().cwiseAbs().sum()        // node 0
			+ fExt.segment<3>(9).cwiseAbs().sum()  // node 3
			+ fExt.segment<3>(12).cwiseAbs().sum() // node 4
			+ fExt.segment<3>(21).cwiseAbs().sum();// node 7
		checkClose(f, "(2b) off-face dofs all zero", offFaceSum, 0.0, 1e-9);

		// (3) amplitude scaling.
		VectorXd fExt2;
		asmb.assembleExternalForce(*mesh, 0.75, bcs.pressureLoads, fExt2);
		check(f, "(3) fExt scales 1.5x at ramp = 1.5",
			std::abs(fExt2(3) - 1.5 * fExt(3)) < 1e-9);
	}

	// =====================================================================
	// (4) End-to-end dynamic: lateral-confined Hex8 under ramped pressure.
	// =====================================================================
	{
		auto mesh = buildUnitCubeMesh(G, K, rho);

		const double cL    = std::sqrt(M / rho);
		const double dt    = 0.4 / cL;
		const double T_nat = 2.0 * std::numbers::pi
			* std::sqrt(rho * 1.0 / M);
		const double tRamp = 5.0 * T_nat;
		const double tHold = 5.0 * T_nat;
		const double tEnd  = tRamp + tHold;
		const int    nSteps = static_cast<int>(std::ceil(tEnd / dt));

		BoundarySpec spec;
		spec.amplitudes.emplace("smoothRamp",
			std::make_unique<RampAmplitude>(0.0, tRamp, 0.0, 1.0));

		// Constraints: x=0 fix x; y=0/y=1 fix y; z=0/z=1 fix z.
		auto fixComponent = [&](const std::string& group, int comp) {
			DirichletBc d;
			d.groupName = group;
			d.fixed = {false, false, false};
			d.fixed[comp] = true;
			spec.dirichlet.push_back(d);
		};
		fixComponent("xMin", 0);
		fixComponent("yMin", 1);
		fixComponent("yMax", 1);
		fixComponent("zMin", 2);
		fixComponent("zMax", 2);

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

		// Sample u_x of the four loaded-face nodes (1, 2, 5, 6) — averaged
		// laterally to suppress per-node oscillation phase noise.
		std::vector<double> samplesUx;
		samplesUx.reserve(nSteps / 4 + 4);
		const int sampleStart = (3 * nSteps) / 4;
		solver.addObserver(std::make_shared<LambdaObserver>(
			[&](int step, double /*t*/, const StepContext& ctx) {
				if (step >= sampleStart) {
					const VectorXd& u = ctx.mesh.u();
					double uxMean = 0.25 * (u(3) + u(6) + u(15) + u(18));
					samplesUx.push_back(uxMean);
				}
			}));

		solver.run();

		double sum = 0.0;
		for (double s : samplesUx) sum += s;
		const double uxMean = sum / static_cast<double>(samplesUx.size());
		const double epsXxSim = uxMean / 1.0;

		std::printf("\n(4) End-to-end dynamic test:\n");
		std::printf("  pTarget        = %.3e Pa\n", pTarget);
		std::printf("  M              = %.3e Pa\n", M);
		std::printf("  eps_xx (lin.)  = %.3e\n",    epsXxAnalytical);
		std::printf("  eps_xx (sim)   = %.3e  (%zu samples)\n",
			epsXxSim, samplesUx.size());

		check(f, "(4) eps_xx_sim has correct sign (negative)", epsXxSim < 0.0);
		const double relErr = std::abs(epsXxSim - epsXxAnalytical)
			/ std::abs(epsXxAnalytical);
		std::printf("  rel. error     = %.2f %%\n", 100.0 * relErr);
		check(f, "(4) eps_xx_sim within 20 % of linearized P-wave strain",
			relErr < 0.20);
	}

	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
