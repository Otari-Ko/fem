#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "element/hex8.h"
#include "io/gmsh_reader.h"
#include "io/json/config.h"
#include "material/material_orientation.h"
#include "solver/explicit_cd.h"

namespace {

constexpr double dt = 4e-4;
constexpr double damping = 200.0;
constexpr std::array faces{"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"};

void require(bool condition, const char* message)
{
	if (!condition) throw std::runtime_error(message);
}

// Build a fresh, fully integrated mesh with named grain frames, or use one
// material and the first frame for the whole mesh in the homogeneous path.
Mesh makeMesh(const RunConfig& cfg, const std::map<std::string, Matrix3d>& frames,
	bool grouped = true)
{
	const auto& model = cfg.materials.at(0).model;
	std::map<std::string, std::shared_ptr<MaterialModel>> materials;
	for (const auto& [name, Q] : frames) materials.emplace(name, model);
	const auto path = cfg.mesh.path.string();
	Mesh mesh = grouped
		? readGmshMesh(path, ProblemType::ThreeDimensional, materials, cfg.mesh.density, 0, false)
		: readGmshMesh(path, ProblemType::ThreeDimensional, model, cfg.mesh.density, 0, false);
	require(mesh.numElements() == 1000 && mesh.regionNames().size() == (grouped ? 8 : 0),
		"unexpected mesh or grain count");

	std::vector<std::shared_ptr<ConstantOrientation>> orientations;
	if (grouped) {
		for (const auto& name : mesh.regionNames()) {
			orientations.push_back(std::make_shared<ConstantOrientation>(frames.at(name)));
		}
	} else {
		orientations.push_back(std::make_shared<ConstantOrientation>(frames.begin()->second));
	}
	for (int e = 0; e < mesh.numElements(); ++e) {
		mesh.elements()[e]->setOrientation(orientations.at(mesh.elementRegion(e)));
	}
	return mesh;
}

// Cosine ramp from 0 to 1, held at 1 after duration [s].
double ramp(double t, double duration)
{
	return 0.5 * (1.0 - std::cos(std::numbers::pi * std::min(t / duration, 1.0)));
}

// Drive a top face in the specified global direction and record its complete
// reaction history [N]. Side faces are free and the opposite face is fixed.
std::vector<Vector3d> shearReactions(Mesh& mesh, const char* bottom, const char* top,
	const Vector3d& direction)
{
	constexpr double duration = 0.04;
	constexpr double displacement = 0.025;
	const auto& topNodes = mesh.nodeSet(top);
	BoundaryConditions bcs;
	for (int n : mesh.nodeSet(bottom)) {
		for (int d = 0; d < 3; ++d) bcs.fixedDofs.push_back(3 * n + d);
	}
	for (int n : topNodes) {
		for (int d = 0; d < 3; ++d) {
			const double target = displacement * direction(d);
			bcs.prescribedDisp.push_back({3 * n + d, [target](double t) {
				return target * ramp(t, duration);
			}});
		}
	}

	std::vector<Vector3d> history;
	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), {dt, duration, damping});
	solver.addObserver(std::make_shared<LambdaObserver>([&](int, double, const StepContext& ctx) {
		Vector3d force = Vector3d::Zero();
		for (int n : topNodes) {
			force += ctx.fInt.segment<3>(3 * n) - ctx.fExt.segment<3>(3 * n);
		}
		require(force.allFinite(), "nonfinite shear reaction");
		history.push_back(force);
	}));
	solver.run();
	return history;
}

// Maximum vector mismatch over all steps, relative to the peak reference force.
double reactionError(const std::vector<Vector3d>& reference,
	const std::vector<Vector3d>& actual, const Matrix3d& W)
{
	require(reference.size() == actual.size() && reference.size() > 1, "different history lengths");
	double peak = 0.0, error = 0.0;
	for (std::size_t i = 0; i < reference.size(); ++i) {
		peak = std::max(peak, reference[i].norm());
		error = std::max(error, (actual[i] - W * reference[i]).norm());
	}
	require(peak > 1.0, "negligible shear reaction");
	return error / peak;
}

// Read the largest accumulated slip over all integration points.
double maxSlip(const Mesh& mesh)
{
	double peak = 0.0;
	for (const auto& element : mesh.elements()) {
		for (int p = 0; p < element->numGaussPoints(); ++p) {
			const double A = element->gaussPointState(p).odqvist;
			require(std::isfinite(A) && A >= 0.0, "invalid accumulated slip");
			peak = std::max(peak, A);
		}
	}
	return peak;
}

// Apply affine shear on the entire exterior, hold it, and read the elastic
// modulus from current-volume-weighted cached Cauchy stress [MPa].
void checkElasticBounds(Mesh& mesh)
{
	constexpr double gamma = 1e-4;
	constexpr double duration = 0.012;
	constexpr double end = 0.18;
	std::vector<bool> boundary(mesh.numNodes(), false);
	for (const auto* name : faces) {
		for (int n : mesh.nodeSet(name)) boundary[n] = true;
	}
	require(std::count(boundary.begin(), boundary.end(), true) == 602,
		"affine conditions must cover all exterior nodes");
	BoundaryConditions bcs;
	for (int n = 0; n < mesh.numNodes(); ++n) {
		if (!boundary[n]) continue;
		bcs.prescribedDisp.push_back({3 * n, [target = gamma * mesh.X0()(3 * n + 1)](double t) {
			return target * ramp(t, duration);
		}});
		bcs.prescribedDisp.push_back({3 * n + 1, [](double) { return 0.0; }});
		bcs.prescribedDisp.push_back({3 * n + 2, [](double) { return 0.0; }});
	}

	double residual = 0.0;
	int samples = 0;
	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), {dt, end, damping});
	solver.addObserver(std::make_shared<LambdaObserver>([&](int, double t, const StepContext& ctx) {
		if (t <= end - 0.004) return;
		double freeForce2 = 0.0, boundaryForce2 = 0.0;
		for (int n = 0; n < mesh.numNodes(); ++n) {
			const double force2 = ctx.fInt.segment<3>(3 * n).squaredNorm();
			(boundary[n] ? boundaryForce2 : freeForce2) += force2;
		}
		const double ratio = std::sqrt(freeForce2 / boundaryForce2);
		require(std::isfinite(ratio), "nonfinite equilibrium residual");
		residual = std::max(residual, ratio);
		++samples;
	}));
	solver.run();

	double shearIntegral = 0.0, volume = 0.0;
	for (const auto& element : mesh.elements()) {
		const auto& hex = static_cast<const Hex8&>(*element);
		Eigen::Matrix<double, 8, 3> u;
		for (int i = 0; i < hex.numNodes(); ++i) {
			u.row(i) = mesh.u().segment<3>(3 * hex.nodeIds()[i]).transpose();
		}
		for (const auto& gp : hex.gaussPoints()) {
			const Matrix3d F = Matrix3d::Identity() + u.transpose() * gp.dNdX();
			const double dV = F.determinant() * gp.detJe() * gp.weight();
			require(std::isfinite(dV) && dV > 0.0, "invalid current integration volume");
			shearIntegral += gp.state().T_cauchy(0, 1) * dV;
			volume += dV;
		}
	}
	const double modulus = shearIntegral / (volume * gamma);
	constexpr double delta = 107300.0 - 60900.0, c44 = 28300.0;
	constexpr double voigt = (delta + 3.0 * c44) / 5.0;
	constexpr double reuss = 5.0 * delta * c44 / (4.0 * c44 + 3.0 * delta);
	std::printf("  elastic [MPa]: Reuss=%.6f apparent=%.6f Voigt=%.6f; residual=%.3e\n",
		reuss, modulus, voigt, residual);
	require(samples > 1 && residual < 1e-5, "elastic shear did not reach equilibrium");
	require(maxSlip(mesh) == 0.0, "elastic shear activated plastic slip");
	require(reuss <= modulus && modulus <= voigt, "shear modulus outside Reuss/Voigt estimates");
}

} // namespace

int main(int argc, char** argv)
{
	try {
		require(argc == 4, "expected base, rotated and repeated input configurations");
		const auto base = loadRunConfig(argv[1]);
		const auto rotated = loadRunConfig(argv[2]);
		const auto repeat = loadRunConfig(argv[3]);
		const auto& frames = base.materials.at(0).grainOrientations;
		const auto& rotatedFrames = rotated.materials.at(0).grainOrientations;
		Mesh polycrystal = makeMesh(base, frames);
		Mesh rotatedMesh = makeMesh(rotated, rotatedFrames);

		Matrix3d W;
		W << 0, -1, 0, 1, 0, 0, 0, 0, 1;
		require(polycrystal.numNodes() == rotatedMesh.numNodes(), "rotated node count changed");
		for (int n = 0; n < polycrystal.numNodes(); ++n) {
			require(rotatedMesh.X0().segment<3>(3 * n) == W * polycrystal.X0().segment<3>(3 * n),
				"incorrect rotated node coordinates");
		}
		const std::array rotatedFaces{"ymin", "ymax", "xmax", "xmin", "zmin", "zmax"};
		for (std::size_t i = 0; i < faces.size(); ++i) {
			require(polycrystal.nodeSet(faces[i]) == rotatedMesh.nodeSet(rotatedFaces[i]),
				"incorrect rotated face groups");
		}
		for (const auto& [name, Q] : frames) {
			require((rotatedFrames.at(name) - W * Q).norm() < 1e-14, "incorrect rotated crystal axes");
		}

		const auto reaction = shearReactions(polycrystal, "ymin", "ymax", Vector3d::UnitX());
		const auto rotatedReaction = shearReactions(rotatedMesh, "xmax", "xmin", W * Vector3d::UnitX());
		const double rotationError = reactionError(reaction, rotatedReaction, W);
		const double polySlip = maxSlip(polycrystal);
		std::printf("  rotated reaction error=%.3e; max slip=%.6g\n", rotationError, polySlip);
		require(rotationError < 1e-12 && polySlip > 0.0 && maxSlip(rotatedMesh) > 0.0,
			"3D plastic shear is not rotation covariant");

		auto commonFrames = frames;
		for (auto& [name, Q] : commonFrames) Q = frames.begin()->second;
		Mesh grouped = makeMesh(base, commonFrames);
		Mesh mono = makeMesh(base, commonFrames, false);
		const auto groupedReaction = shearReactions(grouped, "ymin", "ymax", Vector3d::UnitX());
		const auto monoReaction = shearReactions(mono, "ymin", "ymax", Vector3d::UnitX());
		const double uniformError = reactionError(monoReaction, groupedReaction, Matrix3d::Identity());
		const double uniformSlip = maxSlip(grouped);
		std::printf("  common-frame reaction error=%.3e; max slip=%.6g\n", uniformError, uniformSlip);
		require(uniformError < 1e-12 && uniformSlip > 0.0, "grouping changed the uniform crystal response");

		Mesh repeatedMesh = makeMesh(repeat, repeat.materials.at(0).grainOrientations);
		const auto repeatedReaction = shearReactions(repeatedMesh, "ymin", "ymax", Vector3d::UnitX());
		require(repeatedReaction == reaction, "same seed changed the reaction history");
		std::printf("  repeated reaction: %zu identical samples\n", reaction.size());

		Mesh elastic = makeMesh(base, frames);
		checkElasticBounds(elastic);
		std::printf("PASS\n");
		return EXIT_SUCCESS;
	} catch (const std::exception& error) {
		std::printf("FAIL: %s\n", error.what());
		return EXIT_FAILURE;
	}
}
