#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "bc/compile_bcs.h"
#include "element/hex8.h"
#include "element/quad4.h"
#include "io/bc_json.h"
#include "material/neo_hookean.h"
#include "quadrature/quadrature_rules.h"

namespace {

void require(bool condition, const char* message)
{
	if (!condition) {
		throw std::runtime_error(message);
	}
}

Mesh squareMesh(double rightMidpoint = 0.5)
{
	VectorXd coords(18);
	coords << 0, 0, 0.5, 0, 1, 0,
		0, 0.5, 0.5, 0.5, 1, rightMidpoint,
		0, 1, 0.5, 1, 1, 1;
	std::vector<std::unique_ptr<Element>> elements;
	for (const auto& nodes : {std::array{0, 1, 4, 3}, std::array{1, 2, 5, 4},
		std::array{3, 4, 7, 6}, std::array{4, 5, 8, 7}}) {
		elements.push_back(std::make_unique<Quad4>(nodes, quadratureQuad2x2()));
	}
	return Mesh(2, std::move(coords), std::move(elements),
		std::make_shared<NeoHookean>(1.0, 2.0), 1.0);
}

class TestAssembler final : public Assembler {
public:
	void assembleInternalForce(Mesh& mesh, double, VectorXd& fInt) override
	{
		fInt.setZero(mesh.numDofs());
	}

	void assembleLumpedMass(const Mesh& mesh, VectorXd& mass) override
	{
		mass.setOnes(mesh.numDofs());
		mass.segment<2>(10).setConstant(3.0);
	}

	void assembleExternalForce(const Mesh& mesh, double,
		const std::vector<PressureLoad>&, VectorXd& fExt) override
	{
		fExt.setZero(mesh.numDofs());
		fExt(10) = 2.0;
	}
};

void checkFourNodeClassIn3D()
{
	VectorXd coords(24);
	coords << 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
		0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1;
	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(std::make_unique<Hex8>(
		std::array{0, 1, 2, 3, 4, 5, 6, 7}, quadratureHex2x2x2()));
	Mesh mesh(3, std::move(coords), std::move(elements),
		std::make_shared<NeoHookean>(1.0, 2.0), 1.0);

	// Exercise the solver with compiled links, independently of mesh pairing.
	BoundaryConditions bcs;
	bcs.FMacro = [](double t) {
		Matrix3d FMacro = Matrix3d::Identity();
		FMacro(2, 0) = 0.1;
		FMacro(2, 1) = 0.2;
		FMacro(0, 1) = 2.0 * t * t;
		return FMacro;
	};
	bcs.periodicClasses.push_back({
		.referenceNode = 0,
		.dependentNodes = {1, 2, 3},
		.referenceOffsets = {Vector3d(1, 0, 0), Vector3d(1, 1, 0), Vector3d(0, 1, 0)}
	});
	TestAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), {0.1, 0.1});
	solver.run();
	for (int node = 0; node < 4; ++node) {
		const double x = mesh.X0()(3 * node);
		const double y = mesh.X0()(3 * node + 1);
		require(std::abs(mesh.u()(3 * node + 2) - (0.1 * x + 0.2 * y - 0.15)) < 1e-12,
			"Four-node projection must preserve the mean and enforce the z offsets");
		require(std::abs(mesh.u()(3 * node) - 0.02 * (y - 0.5)) < 1e-12,
			"Non-proportional history must enforce the independent x offsets");
		require(mesh.a()(3 * node) == 0.0, "Periodic displacements leave x accelerations untouched");
		const double expectedAcceleration = node == 3 ? 2.0 / 3.0 : 0.0;
		require(std::abs(mesh.a()(3 * node + 1) - expectedAcceleration) < 1e-12,
			"Periodic displacements leave y accelerations untouched");
	}
}

} // namespace

int main()
{
	checkFourNodeClassIn3D();
	const auto spec = parseBoundarySpecFromJsonString(R"({
		"amplitudes": {
			"load": { "type": "sine", "omega": 1.0, "phase": 1.0, "amp": 1.0 }
		},
		"boundary": [
			{ "kind": "periodic", "H": [[0.1, 0.2], [0.0, 0.0]], "amplitude": "load" }
		]
	})");
	Mesh mesh = squareMesh();
	auto bcs = compileBoundarySpec(spec, mesh, ProblemType::PlaneStrain);
	require(bcs.periodicClasses.size() == 3, "Expected corner and two side classes");

	TestAssembler assembler;
	constexpr double dt = 0.1;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), {dt, 0.3});
	solver.addObserver(std::make_shared<LambdaObserver>([&](int, double t, const StepContext& ctx) {
		const double jump = 0.1 * std::sin(t + 1.0);
		const double acceleration = 2.0 / 3.0;
		const double center = 0.25 * acceleration * t * t;
		require(std::abs(ctx.mesh.u()(6) - (center - 0.5 * jump)) < 1e-12,
			"Symmetric position correction must preserve the predicted center");
		require(std::abs(ctx.mesh.u()(10) - ctx.mesh.u()(6) - jump) < 1e-12,
			"Periodic displacement");
		require(ctx.mesh.v()(6) == 0.0 && std::abs(ctx.mesh.v()(10) - acceleration * t) < 1e-12,
			"Periodic displacements leave integrated velocities untouched");
		require(ctx.mesh.a()(6) == 0.0 && std::abs(ctx.mesh.a()(10) - acceleration) < 1e-12,
			"Periodic displacements leave accelerations untouched");
		require(ctx.mDiag(6) == 1.0 && ctx.mDiag(10) == 3.0,
			"Periodic position correction must preserve the assembled masses");
		require(std::abs(ctx.mesh.u()(16) - 3.0 * jump) < 1e-12, "Corner jump");
		require(ctx.mesh.u().head<2>().isZero(), "Anchor displacement");
	}));
	solver.run();

	const auto constantSpec = parseBoundarySpecFromJsonString(R"({
		"amplitudes": { "load": { "type": "constant", "value": 1.0 } },
		"boundary": [
			{ "kind": "periodic", "H": [[0.1, 0.2], [0.0, 0.0]], "amplitude": "load" }
		]
	})");
	Mesh affineMesh = squareMesh();
	Matrix2d h;
	h << 0.1, 0.2, 0.0, 0.0;
	for (int node = 0; node < affineMesh.numNodes(); ++node) {
		affineMesh.u().segment<2>(2 * node) = h * affineMesh.X0().segment<2>(2 * node);
	}
	const VectorXd expected = affineMesh.u();
	SerialAssembler serial;
	ExplicitCDSolver affineSolver(affineMesh, serial,
		compileBoundarySpec(constantSpec, affineMesh, ProblemType::PlaneStrain), {dt, 0.2});
	affineSolver.run();
	require(affineMesh.u().isApprox(expected, 1e-12), "Homogeneous affine equilibrium");

	for (const auto problem : {ProblemType::PlaneStrain, ProblemType::PlaneStress}) {
		Mesh invalid = squareMesh(problem == ProblemType::PlaneStrain ? 0.6 : 0.5);
		bool rejected = false;
		try {
			compileBoundarySpec(spec, invalid, problem);
		} catch (const std::invalid_argument&) {
			rejected = true;
		}
		require(rejected, "Invalid mesh or unsupported kinematics must be rejected");
	}
}
