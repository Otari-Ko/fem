// Step tension on a laterally confined Neo-Hookean cube.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "element/hex8.h"
#include "io/time_probe.h"
#include "material/neo_hookean.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

namespace {

constexpr double mu = 3.846e5;
constexpr double bulk = 8.333e5;
constexpr double rho = 1000.0;
constexpr double stretch = 1.01;
constexpr double equilibriumU = stretch - 1.0;
constexpr double initialV = 0.1;
constexpr double dt = 1.0e-3;
constexpr double tEnd = 1.0;
constexpr std::array<int, 4> left{0, 9, 12, 21};
constexpr std::array<int, 4> right{3, 6, 15, 18};

struct Response {
	bool stepEquations = true;
	double minTailU = 1.0;
	double maxTailU = -1.0;
	double maxTailV = 0.0;
	double reaction = 0.0;
};

// Nominal tensile stress for F = diag(stretch, 1, 1), as in test_uniaxial_3d.
double tensileForce()
{
	return (2.0 * mu / 3.0) * std::pow(stretch, -5.0 / 3.0) * (stretch * stretch - 1.0)
		+ (bulk / 10.0) * (std::pow(stretch, 4.0) - std::pow(stretch, -6.0));
}

// Observe the entire trajectory and the final reaction from the real solver.
Response run(TimeStepping ts)
{
	VectorXd X0(24);
	X0 << 0,0,0,  1,0,0,  1,1,0,  0,1,0,
	      0,0,1,  1,0,1,  1,1,1,  0,1,1;
	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(std::make_unique<Hex8>(
		std::array<int, 8>{0, 1, 2, 3, 4, 5, 6, 7}, quadratureHex2x2x2()));
	Mesh mesh(3, X0, std::move(elements), std::make_shared<NeoHookean>(mu, bulk), rho);

	BoundaryConditions bcs;
	for (int dof = 0; dof < mesh.numDofs(); ++dof) {
		if (std::find(right.begin(), right.end(), dof) == right.end()) {
			bcs.fixedDofs.push_back(dof);
		} else {
			mesh.v()(dof) = initialV;
		}
	}
	const double load = tensileForce();
	bcs.pressureLoads.push_back({
		mesh.elements().front()->makeSurfaceElement(3, quadratureQuad2x2()),
		[load](double) { return -load; }
	});

	Response result;
	VectorXd uPrev, vPrev, aPrev;
	ReactionForceProbe reaction("left_x", std::vector<int>(left.begin(), left.end()));
	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);
	solver.addObserver(std::make_shared<LambdaObserver>([&](int step, double t, const StepContext& ctx) {
		const auto& u = ctx.mesh.u();
		const auto& v = ctx.mesh.v();
		const auto& a = ctx.mesh.a();
		for (int dof : right) {
			const double b = (ctx.fExt(dof) - ctx.fInt(dof)) / ctx.mDiag(dof);
			double uExpected = 0.0;
			double vExpected = initialV;
			if (step > 0) {
				uExpected = uPrev(dof) + (dt * vPrev(dof) + 0.5 * dt * dt * aPrev(dof));
				vExpected = vPrev(dof) + 0.5 * dt * (aPrev(dof) + b);
			}
			if (ts.damping == 0.0) {
				result.stepEquations &= std::bit_cast<uint64_t>(u(dof)) == std::bit_cast<uint64_t>(uExpected)
					&& std::bit_cast<uint64_t>(v(dof)) == std::bit_cast<uint64_t>(vExpected)
					&& std::bit_cast<uint64_t>(a(dof)) == std::bit_cast<uint64_t>(b);
			} else {
				if (step > 0) vExpected /= 1.0 + 0.5 * dt * ts.damping;
				const double aExpected = b - ts.damping * vExpected;
				result.stepEquations &= std::abs(u(dof) - uExpected) < 1e-13
					&& std::abs(v(dof) - vExpected) < 1e-13
					&& std::abs(a(dof) - aExpected) < 1e-10;
			}
			if (t >= 0.8 * tEnd) {
				result.minTailU = std::min(result.minTailU, u(dof));
				result.maxTailU = std::max(result.maxTailU, u(dof));
				result.maxTailV = std::max(result.maxTailV, std::abs(v(dof)));
			}
		}
		uPrev = u;
		vPrev = v;
		aPrev = a;
		reaction.evaluate(ctx, &result.reaction);
	}));
	solver.run();
	return result;
}

} // namespace

int main()
{
	const double omega = std::sqrt(2.0 * (bulk + 4.0 * mu / 3.0) / rho);
	const Response undamped = run({dt, tEnd});
	const Response damped = run({dt, tEnd, 2.0 * omega});
	const double relReactionError = std::abs(damped.reaction / tensileForce() + 1.0);
	std::printf("  equilibrium u = %.9e, force = %.9e\n", equilibriumU, tensileForce());
	std::printf("  late u range, alpha=0: [%.9e, %.9e]\n",
		undamped.minTailU, undamped.maxTailU);
	std::printf("  late u range, alpha=%.3f: [%.9e, %.9e], max |v| = %.3e\n",
		2.0 * omega, damped.minTailU, damped.maxTailU, damped.maxTailV);
	std::printf("  relative reaction error = %.3e\n", relReactionError);

	const bool ok = undamped.stepEquations && damped.stepEquations
		&& undamped.minTailU < 0.5 * equilibriumU
		&& undamped.maxTailU > 1.5 * equilibriumU
		&& std::abs(damped.minTailU / equilibriumU - 1.0) < 1e-7
		&& std::abs(damped.maxTailU / equilibriumU - 1.0) < 1e-7
		&& damped.maxTailV < 1e-8 && relReactionError < 1e-7;
	std::printf("test_damping: %s (step equations alpha=0 / alpha>0: %d / %d)\n",
		ok ? "PASS" : "FAIL", undamped.stepEquations, damped.stepEquations);
	return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
