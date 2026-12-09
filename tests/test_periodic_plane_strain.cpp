#include <array>
#include <cmath>
#include <filesystem>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "bc/compile_bcs.h"
#include "element/hex8.h"
#include "element/quad4.h"
#include "io/bc_json.h"
#include "io/gmsh_reader.h"
#include "io/json/config.h"
#include "io/output_fields_standard.h"
#include "io/vtk_snapshot_observer.h"
#include "material/neo_hookean.h"
#include "quadrature/quadrature_rules.h"

namespace {

void require(bool condition, const char* message)
{
	if (!condition) {
		throw std::runtime_error(message);
	}
}

void requireStationaryCenterOfMass(const StepContext& ctx)
{
	const int dim = ctx.mesh.dim();
	const Eigen::Map<const MatrixXd> mass(ctx.mDiag.data(), dim, ctx.mesh.numNodes());
	for (const VectorXd* values : {&ctx.mesh.u(), &ctx.mesh.v(), &ctx.mesh.a()}) {
		const Eigen::Map<const MatrixXd> field(values->data(), dim, ctx.mesh.numNodes());
		const VectorXd mean = (mass.array() * field.array()).rowwise().sum()
			/ mass.array().rowwise().sum();
		require(mean.isZero(1e-12), "Periodic center-of-mass motion must vanish");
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

void checkMassDamping()
{
	Mesh mesh = squareMesh();
	mesh.v()(0) = 1.0;
	TestAssembler assembler;
	constexpr double dt = 0.1;
	constexpr double damping = 2.0;
	ExplicitCDSolver solver(mesh, assembler, {}, {dt, 0.3, damping});
	double expectedDisplacement = 0.0;
	solver.addObserver(std::make_shared<LambdaObserver>([&](int step, double, const StepContext& ctx) {
		const double expectedVelocity = step == 0 ? 1.0 : 0.9 * std::pow(9.0 / 11.0, step - 1);
		if (step != 0) {
			expectedDisplacement += dt * expectedVelocity;
		}
		require(std::abs(ctx.mesh.u()(0) - expectedDisplacement) < 1e-12,
			"Mass damping must dissipate free motion according to the central-difference update");
		require(std::abs(ctx.mesh.v()(0) - expectedVelocity) < 1e-12,
			"Damped velocity must match the displacement increment");
	}));
	solver.run();
}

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
		require(std::abs(mesh.u()(3 * node + 2) - (0.1 * x + 0.2 * y - 1.0 / 6.0)) < 1e-12,
			"Four-node projection must preserve the mass-weighted mean and enforce the z offsets");
		require(std::abs(mesh.u()(3 * node) - 0.02 * (y - 0.5)) < 1e-12,
			"Non-proportional history must enforce the independent x offsets");
		require(mesh.a()(3 * node) == 0.0, "No x acceleration under a purely y force");
		const double expectedAcceleration = node == 3 ? 2.0 / 3.0 : 0.0;
		require(std::abs(mesh.a()(3 * node + 1) - mesh.a()(13) - expectedAcceleration) < 1e-12,
			"Center-of-mass correction must preserve acceleration differences");
	}
}

enum class CubeElement { Hex8, Tet4 };

Mesh cubeMesh(double faceNodeY = 0.5, int subdivisions = 2)
{
	const int row = subdivisions + 1;
	const int layer = row * row;
	VectorXd coords(3 * layer * row);
	for (int node = 0; node < layer * row; ++node) {
		coords.segment<3>(3 * node) =
			Vector3d(node % row, node / row % row, node / layer) / subdivisions;
	}
	if (subdivisions == 2) {
		coords(3 * 14 + 1) = faceNodeY;
	}
	std::vector<std::unique_ptr<Element>> elements;
	for (int k = 0; k < subdivisions; ++k) {
		for (int j = 0; j < subdivisions; ++j) {
			for (int i = 0; i < subdivisions; ++i) {
				const int n = i + row * j + layer * k;
				const std::array nodes{n, n + 1, n + row + 1, n + row,
					n + layer, n + layer + 1, n + layer + row + 1, n + layer + row};
				elements.push_back(std::make_unique<Hex8>(nodes, quadratureHex2x2x2()));
			}
		}
	}
	return Mesh(3, std::move(coords), std::move(elements),
		std::make_shared<NeoHookean>(1.0, 2.0), 1.0);
}

Mesh simpleShearCube(CubeElement elementType)
{
	if (elementType == CubeElement::Hex8) {
		return cubeMesh(0.5, 5);
	}
	const auto meshPath = std::filesystem::path(__FILE__).parent_path() / "fixtures/periodic_cube_tet4.msh";
	return readGmshMesh(meshPath.string(), ProblemType::ThreeDimensional,
		std::make_shared<NeoHookean>(1.0, 2.0), 1.0);
}

BoundarySpec shearRampAndHold()
{
	std::vector<std::pair<double, double>> ramp;
	for (int i = 0; i <= 100; ++i) {
		const double fraction = i / 100.0;
		ramp.emplace_back(2.0 * fraction, 0.5 * (1.0 - std::cos(std::numbers::pi * fraction)));
	}
	BoundarySpec spec;
	spec.amplitudes.emplace("load", std::make_unique<TableAmplitude>(std::move(ramp)));
	spec.periodic.emplace();
	spec.periodic->H = Matrix3d::Zero();
	spec.periodic->H(0, 1) = 0.2;
	spec.periodic->amplitudeName = "load";
	return spec;
}

void checkHomogeneous3DSimpleShear(CubeElement elementType, const std::filesystem::path& outputDir,
	const BoundarySpec& spec, bool checkSettledState)
{
	constexpr double dt = 1.0 / 8192.0;
	constexpr double tolerance = 1e-7;
	Mesh periodic = simpleShearCube(elementType);
	Mesh dirichlet = simpleShearCube(elementType);
	auto periodicBcs = compileBoundarySpec(spec, periodic, ProblemType::ThreeDimensional);
	// Both runs use a uniform nodal mass.
	const Eigen::Map<const MatrixXd> reference(periodic.X0().data(), 3, periodic.numNodes());
	const double centerY = reference.row(1).mean();
	const auto shear = [fMacro = periodicBcs.FMacro](double t) {
		return fMacro(t)(0, 1);
	};
	BoundaryConditions dirichletBcs;
	for (int node = 0; node < dirichlet.numNodes(); ++node) {
		const Vector3d X = dirichlet.X0().segment<3>(3 * node);
		if ((X.array() == 0.0).any() || (X.array() == 1.0).any()) {
			dirichletBcs.prescribedDisp.push_back({3 * node, [shear, y = X.y() - centerY](double t) {
				return shear(t) * y;
			}});
			dirichletBcs.fixedDofs.push_back(3 * node + 1);
			dirichletBcs.fixedDofs.push_back(3 * node + 2);
		}
	}

	SerialAssembler assembler(5e-7);
	const TimeStepping time{dt, 4.0, 8.0};
	ExplicitCDSolver dirichletSolver(dirichlet, assembler, std::move(dirichletBcs), time);
	ExplicitCDSolver periodicSolver(periodic, assembler, std::move(periodicBcs), time);
	if (!outputDir.empty()) {
		const auto meshDir = outputDir / (elementType == CubeElement::Hex8 ? "hex8" : "tet4");
		const auto attachOutput = [&meshDir](ExplicitCDSolver& solver, const char* boundary) {
			VtkWriter writer((meshDir / boundary).string(), "shear");
			std::vector<std::unique_ptr<OutputField>> fields;
			fields.push_back(std::make_unique<CauchyStressField>());
			fields.push_back(std::make_unique<VonMisesField>());
			writer.setCellFields(std::move(fields));
			solver.addObserver(std::make_shared<VtkSnapshotObserver>(std::move(writer), 128));
		};
		attachOutput(dirichletSolver, "dirichlet");
		attachOutput(periodicSolver, "periodic");
	}
	dirichletSolver.run();
	periodicSolver.run();
	if (!checkSettledState) {
		require(periodic.u().allFinite() && dirichlet.u().allFinite(),
			"Simple shear cycle must finish with finite displacements");
		return;
	}

	const double maxShear = shear(time.tEnd);
	VectorXd expectedDisplacement = VectorXd::Zero(periodic.numDofs());
	for (int node = 0; node < periodic.numNodes(); ++node) {
		expectedDisplacement(3 * node) = maxShear * (periodic.X0()(3 * node + 1) - centerY);
	}
	Matrix3d F = Matrix3d::Identity();
	F(0, 1) = maxShear;
	const Matrix3d b = F * F.transpose();
	const Matrix3d expectedStress = b - b.trace() / 3.0 * Matrix3d::Identity();
	require((periodic.u() - dirichlet.u()).isZero(tolerance),
		"Periodic and prescribed boundary displacements must give the same settled shear field");
	// At J = 1 and mu = 1, the Neo-Hookean Cauchy stress is dev(F F^T).
	for (Mesh* mesh : {&periodic, &dirichlet}) {
		require((mesh->u() - expectedDisplacement).isZero(tolerance),
			"Homogeneous simple shear must produce affine displacement at every node");
		for (const auto& element : mesh->elements()) {
			const Matrix3d stress = element->computeAverageCauchyStress(mesh->X0(), mesh->u());
			require((stress - expectedStress).isZero(tolerance),
				"Cauchy stress must match homogeneous simple shear in every element");
		}
	}
}

void checkAutomatic3DLinks()
{
	const auto spec = parseBoundarySpecFromJsonString(R"({
		"amplitudes": { "load": { "type": "sine", "omega": 1.0, "phase": 0.0, "amp": 1.0 } },
		"boundary": [
			{ "kind": "periodic", "H": [[0.05, 0.1, 0.03], [0, 0, 0.04], [0.02, 0, 0]],
			  "amplitude": "load" }
		]
	})");
	Mesh mesh = cubeMesh();
	auto bcs = compileBoundarySpec(spec, mesh, ProblemType::ThreeDimensional);
	require(bcs.fixedDofs.empty(), "Periodic BC must not add point supports");
	std::array<int, 9> classCounts{};
	for (const auto& group : bcs.periodicClasses) {
		require(group.dependentNodes.size() < classCounts.size() - 1, "Invalid 3D class size");
		++classCounts[group.dependentNodes.size() + 1];
	}
	require(classCounts[2] == 3 && classCounts[4] == 3 && classCounts[8] == 1,
		"Expected face, edge and corner classes of a 2-by-2-by-2 cube");

	Matrix3d h;
	h << 0.05, 0.1, 0.03, 0, 0, 0.04, 0.02, 0, 0;
	SerialAssembler assembler;
	VectorXd assembledMass;
	assembler.assembleLumpedMass(mesh, assembledMass);
	require(assembledMass.maxCoeff() > assembledMass.minCoeff(), "Cube has unequal assembled masses");
	VectorXd uniformMass;
	SerialAssembler uniformAssembler(0.125);
	uniformAssembler.assembleLumpedMass(mesh, uniformMass);
	require(uniformMass.isApprox(VectorXd::Constant(mesh.numDofs(), 0.125), 1e-12),
		"Prescribed nodal mass must fill every diagonal entry");
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), {0.01, 0.05});
	solver.addObserver(std::make_shared<LambdaObserver>([&](int, double t, const StepContext& ctx) {
		requireStationaryCenterOfMass(ctx);
		const std::array strides{1, 3, 9};
		for (int axis = 0; axis < 3; ++axis) {
			for (int node = 0; node < 27; ++node) {
				if ((node / strides[axis]) % 3 == 0) {
					const int opposite = node + 2 * strides[axis];
					const Vector3d difference = ctx.mesh.u().segment<3>(3 * opposite)
						- ctx.mesh.u().segment<3>(3 * node);
					require((difference - std::sin(t) * h.col(axis)).isZero(1e-12),
						"Periodic displacement difference on a 3D face");
				}
			}
		}
	}));
	solver.run();

	bool rejected = false;
	try {
		Mesh mismatch = cubeMesh(0.52);
		compileBoundarySpec(spec, mismatch, ProblemType::ThreeDimensional);
	} catch (const std::invalid_argument&) {
		rejected = true;
	}
	require(rejected, "Mismatched 3D face nodes must be rejected");

	Mesh surfaceOnly = cubeMesh(0.5, 1);
	surfaceOnly.u().setConstant(0.1);
	surfaceOnly.v().setConstant(0.2);
	ExplicitCDSolver surfaceSolver(surfaceOnly, assembler,
		compileBoundarySpec(spec, surfaceOnly, ProblemType::ThreeDimensional), {0.01, 0.05, 2.0});
	surfaceSolver.addObserver(std::make_shared<LambdaObserver>([](int, double, const StepContext& ctx) {
		requireStationaryCenterOfMass(ctx);
	}));
	surfaceSolver.run();

	Mesh withDirichlet = cubeMesh();
	withDirichlet.addNodeSet("center", {13});
	BoundarySpec combined;
	combined.periodic = spec.periodic;
	combined.amplitudes.emplace("load", std::make_unique<ConstantAmplitude>(1.0));
	combined.dirichlet.push_back({
		.groupName = "center",
		.fixed = {true, true, false},
		.baseValue = Vector3d(0.01, 0.0, 0.0),
		.amplitudeName = {}
	});
	ExplicitCDSolver combinedSolver(withDirichlet, assembler,
		compileBoundarySpec(combined, withDirichlet, ProblemType::ThreeDimensional), {0.01, 0.05, 2.0});
	combinedSolver.addObserver(std::make_shared<LambdaObserver>([](int, double, const StepContext& ctx) {
		requireStationaryCenterOfMass(ctx);
		require(ctx.mesh.u()(39) == 0.01 && ctx.mesh.u()(40) == 0.0,
			"Center-of-mass correction must preserve explicit Dirichlet displacements");
	}));
	combinedSolver.run();
}

} // namespace

int main(int argc, char** argv)
{
	checkMassDamping();
	checkFourNodeClassIn3D();
	checkAutomatic3DLinks();
	const std::filesystem::path outputDir = argc >= 2 ? argv[1] : std::filesystem::path{};
	const bool useProjectHistory = argc == 3;
	const auto shearSpec = useProjectHistory
		? parseBoundarySpecFromJsonString(loadRunConfig(argv[2]).boundarySection.dump())
		: shearRampAndHold();
	checkHomogeneous3DSimpleShear(CubeElement::Hex8, outputDir, shearSpec, !useProjectHistory);
	checkHomogeneous3DSimpleShear(CubeElement::Tet4, outputDir, shearSpec, !useProjectHistory);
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
	require(bcs.fixedDofs.empty(), "Periodic BC must not add point supports");

	TestAssembler assembler;
	constexpr double dt = 0.1;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), {dt, 0.3});
	solver.addObserver(std::make_shared<LambdaObserver>([&](int, double t, const StepContext& ctx) {
		const double jump = 0.1 * std::sin(t + 1.0);
		const double acceleration = 2.0 / 3.0;
		requireStationaryCenterOfMass(ctx);
		require(std::abs(ctx.mesh.u()(6) - ctx.mesh.u()(8) - (0.25 * t * t - 0.75 * jump)) < 1e-12,
			"Periodic class correction must preserve its mass-weighted mean before the uniform translation");
		require(std::abs(ctx.mesh.u()(10) - ctx.mesh.u()(6) - jump) < 1e-12,
			"Periodic displacement");
		require(std::abs(ctx.mesh.v()(10) - ctx.mesh.v()(6) - acceleration * t) < 1e-12,
			"Center-of-mass correction must preserve velocity differences");
		require(std::abs(ctx.mesh.a()(10) - ctx.mesh.a()(6) - acceleration) < 1e-12,
			"Center-of-mass correction must preserve acceleration differences");
		require(ctx.mDiag(6) == 1.0 && ctx.mDiag(10) == 3.0,
			"Periodic position correction must preserve the assembled masses");
		require(std::abs(ctx.mesh.u()(16) - ctx.mesh.u()(0) - 3.0 * jump) < 1e-12, "Corner jump");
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
		affineMesh.u().segment<2>(2 * node) = h * (affineMesh.X0().segment<2>(2 * node) - Vector2d::Constant(0.5));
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
