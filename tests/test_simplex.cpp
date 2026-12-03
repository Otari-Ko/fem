#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "element/hex8.h"
#include "element/quad4.h"
#include "element/tet4.h"
#include "element/tri3.h"
#include "io/output_fields_standard.h"
#include "io/vtk_writer.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"

namespace {

void require(bool condition, const char* message) {
	if (!condition) {
		throw std::runtime_error(message);
	}
}

void checkTri3(ProblemType problemType) {
	Tri3 elem({0, 1, 2}, problemType);
	VectorXd X0(6);
	X0 << 1, 0, 3, 0, 1, 1;
	auto material = std::make_shared<NeoHookean>(3.0, 10.0);
	elem.setMaterial(material);
	elem.initializeReferenceCache(X0);
	require(elem.numGaussPoints() == 1, "Tri3 must use its centroid");
	require(elem.gaussPointReferencePosition(0).isApprox(Vector3d(5.0 / 3.0, 1.0 / 3.0, 0)),
		"Tri3 centroid");

	const bool axisymmetric = problemType == ProblemType::Axisymmetric;
	const double volume = axisymmetric ? 2.0 * std::numbers::pi * 5.0 / 3.0 : 1.0;
	VectorXd mass;
	elem.computeLumpedMass(X0, 3.0, mass);
	require(mass.isApprox(VectorXd::Constant(6, volume)), "Tri3 mass");

	VectorXd u = 0.1 * X0;
	VectorXd force;
	elem.computeInternalForce(X0, u, 0.1, force);
	Matrix3d F = 1.1 * Matrix3d::Identity();
	if (problemType == ProblemType::PlaneStrain) {
		F(2, 2) = 1.0;
	} else if (problemType == ProblemType::PlaneStress) {
		const Matrix3d T = elem.computeAverageCauchyStress(X0, u);
		require(std::abs(T(2, 2)) < 1e-10, "Tri3 plane-stress traction");
		require(T(0, 0) > 0.0 && force(2) > 0.0, "Tri3 plane-stress tension");
		return;
	}
	const Matrix3d Pk1st = F * material->computeStressPk2ndProbe(F, elem.gaussPointState(0));
	const double radial = 0.5 * volume * Pk1st(0, 0);
	const double axial = volume * Pk1st(1, 1);
	const double hoop = axisymmetric ? 2.0 * std::numbers::pi * Pk1st(2, 2) / 3.0 : 0.0;
	VectorXd expected(6);
	expected << -radial + hoop, -axial, radial + hoop, 0.0, hoop, axial;
	require(force.isApprox(expected), "Tri3 internal force");
	require(elem.computeAverageCauchyStress(X0, u).isApprox(Pk1st * F.transpose() / F.determinant()),
		"Tri3 cached Cauchy stress");

	if (!axisymmetric) {
		auto edge = elem.makeSurfaceElement(0, quadratureLine1Pt());
		VectorXd pressure;
		edge->computePressureForce(X0, u, 2.0, pressure);
		VectorXd expectedPressure(4);
		expectedPressure << 0.0, 2.2, 0.0, 2.2;
		require(pressure.isApprox(expectedPressure), "Tri3 follower pressure");
	}
}

void checkTet4() {
	Tet4 elem({0, 1, 2, 3});
	VectorXd X0(12);
	X0 << 0, 0, 0, 2, 0, 0, 0, 3, 0, 0, 0, 4;
	auto material = std::make_shared<NeoHookean>(3.0, 10.0);
	elem.setMaterial(material);
	elem.initializeReferenceCache(X0);
	require(elem.numGaussPoints() == 1, "Tet4 must use its centroid");
	require(elem.gaussPointReferencePosition(0).isApprox(Vector3d(0.5, 0.75, 1.0)),
		"Tet4 centroid");

	VectorXd mass;
	elem.computeLumpedMass(X0, 2.0, mass);
	require(mass.isApprox(VectorXd::Constant(12, 2.0)), "Tet4 mass");

	VectorXd u = 0.1 * X0;
	VectorXd force;
	elem.computeInternalForce(X0, u, 0.1, force);
	const Matrix3d F = 1.1 * Matrix3d::Identity();
	const Matrix3d Pk1st = F * material->computeStressPk2ndProbe(F, elem.gaussPointState(0));
	const Vector3d corner = Pk1st.diagonal().cwiseProduct(Vector3d(2.0, 4.0 / 3.0, 1.0));
	VectorXd expected(12);
	expected << -corner, corner(0), 0.0, 0.0, 0.0, corner(1), 0.0, 0.0, 0.0, corner(2);
	require(force.isApprox(expected), "Tet4 internal force");
	require(elem.computeAverageCauchyStress(X0, u).isApprox(Pk1st * F.transpose() / F.determinant()),
		"Tet4 cached Cauchy stress");

	// Positive pressure on z = 0 acts along +z. The deformed area is 3 * 1.1^2.
	auto face = elem.makeSurfaceElement(0, quadratureTri1Pt());
	VectorXd pressure;
	face->computePressureForce(X0, u, 2.0, pressure);
	VectorXd expectedPressure(9);
	expectedPressure << 0, 0, 2.42, 0, 0, 2.42, 0, 0, 2.42;
	require(pressure.isApprox(expectedPressure), "Tet4 follower pressure");
}

void compareAffinePatch(Mesh& reference, Mesh& simplices, const Matrix3d& gradU) {
	const int dim = reference.dim();
	const auto numNodes = reference.numNodes();
	const Eigen::Map<const Eigen::MatrixXd> coords(reference.X0().data(), dim, numNodes);
	const Eigen::MatrixXd displacement = gradU.topLeftCorner(dim, dim) * coords;
	reference.u() = Eigen::Map<const VectorXd>(displacement.data(), displacement.size());
	simplices.u() = reference.u();

	SerialAssembler assembler;
	VectorXd referenceForce;
	VectorXd simplexForce;
	assembler.assembleInternalForce(reference, 0.1, referenceForce);
	assembler.assembleInternalForce(simplices, 0.1, simplexForce);
	const Eigen::Map<const Eigen::MatrixXd> refNodalForce(referenceForce.data(), dim, numNodes);
	const Eigen::Map<const Eigen::MatrixXd> simplexNodalForce(simplexForce.data(), dim, numNodes);

	// Different shape functions distribute the same traction differently
	// among the nodes. Compare the work for every affine virtual displacement:
	// the resultant for translations and the force moment for gradients.
	require((refNodalForce.rowwise().sum() - simplexNodalForce.rowwise().sum()).norm() < 1e-10,
		"Affine patch: internal force resultants differ");
	const Eigen::MatrixXd refMoment = refNodalForce * coords.transpose();
	require(refMoment.norm() > 0.0 && refMoment.isApprox(simplexNodalForce * coords.transpose(), 1e-11),
		"Affine patch: internal virtual work differs");

	const Matrix3d refStress = reference.elements().front()->computeAverageCauchyStress(
		reference.X0(), reference.u());
	for (const auto& elem : simplices.elements()) {
		require(refStress.isApprox(elem->computeAverageCauchyStress(simplices.X0(), simplices.u()), 1e-11),
			"Affine patch: Cauchy stresses differ");
	}

	VectorXd referenceMass;
	VectorXd simplexMass;
	assembler.assembleLumpedMass(reference, referenceMass);
	assembler.assembleLumpedMass(simplices, simplexMass);
	require(std::abs(referenceMass.sum() - simplexMass.sum()) < 1e-12 * referenceMass.sum(),
		"Affine patch: total masses differ");
}

void writePatchSnapshot(Mesh& mesh, const std::string& directory, const std::string& name) {
	VtkWriter writer(directory, name);
	std::vector<std::unique_ptr<OutputField>> fields;
	fields.push_back(std::make_unique<CauchyStressField>());
	fields.push_back(std::make_unique<VonMisesField>());
	writer.setCellFields(std::move(fields));
	writer.writeSnapshot(mesh, 0, 0.0);
}

void compareQuadAndTriangles(
	ProblemType problemType, const std::string& outputDir, const std::string& caseName) {
	VectorXd X0(8);
	X0 << 1, 0, 3, 0, 3, 2, 1, 2;
	auto material = std::make_shared<NeoHookean>(3.0, 10.0);
	std::vector<std::unique_ptr<Element>> quads;
	quads.push_back(std::make_unique<Quad4>(
		std::array{0, 1, 2, 3}, quadratureQuad2x2(), problemType));
	std::vector<std::unique_ptr<Element>> triangles;
	triangles.push_back(std::make_unique<Tri3>(std::array{0, 1, 2}, problemType));
	triangles.push_back(std::make_unique<Tri3>(std::array{0, 2, 3}, problemType));
	Mesh quad(2, X0, std::move(quads), material, 2.0);
	Mesh tri(2, X0, std::move(triangles), material, 2.0);

	Matrix3d gradU = Matrix3d::Zero();
	gradU(0, 0) = 0.12;
	gradU(1, 1) = -0.02;
	gradU(1, 0) = 0.15;
	// In axisymmetry, u_r proportional to R gives constant hoop stretch.
	gradU(0, 1) = problemType == ProblemType::Axisymmetric ? 0.0 : -0.03;
	compareAffinePatch(quad, tri, gradU);
	if (!outputDir.empty()) {
		writePatchSnapshot(quad, outputDir, caseName + "_quad4");
		writePatchSnapshot(tri, outputDir, caseName + "_tri3");
	}
}

void compareHexAndTetrahedra(const std::string& outputDir) {
	VectorXd X0(24);
	X0 << 0, 0, 0, 2, 0, 0, 2, 3, 0, 0, 3, 0,
	      0, 0, 4, 2, 0, 4, 2, 3, 4, 0, 3, 4;
	auto material = std::make_shared<NeoHookean>(3.0, 10.0);
	std::vector<std::unique_ptr<Element>> hexahedra;
	hexahedra.push_back(std::make_unique<Hex8>(
		std::array{0, 1, 2, 3, 4, 5, 6, 7}, quadratureHex1Pt(), 0.05));
	std::vector<std::unique_ptr<Element>> tetrahedra;
	const std::array ring{1, 2, 3, 7, 4, 5};
	// Six tetrahedra around the body diagonal from node 0 to node 6.
	for (std::size_t i = 0; i < ring.size(); ++i) {
		tetrahedra.push_back(std::make_unique<Tet4>(
			std::array{0, ring[i], ring[(i + 1) % ring.size()], 6}));
	}
	Mesh hex(3, X0, std::move(hexahedra), material, 2.0);
	Mesh tet(3, X0, std::move(tetrahedra), material, 2.0);

	Matrix3d gradU;
	gradU << 0.12, -0.03, 0.04, 0.15, -0.02, 0.01, -0.02, 0.08, 0.05;
	compareAffinePatch(hex, tet, gradU);
	if (!outputDir.empty()) {
		writePatchSnapshot(hex, outputDir, "3d_hex8");
		writePatchSnapshot(tet, outputDir, "3d_tet4");
	}
}

} // namespace

int main(int argc, char** argv) {
	const std::string outputDir = argc > 1 ? argv[1] : "";
	checkTri3(ProblemType::PlaneStrain);
	checkTri3(ProblemType::PlaneStress);
	checkTri3(ProblemType::Axisymmetric);
	checkTet4();
	compareQuadAndTriangles(ProblemType::PlaneStrain, outputDir, "plane_strain");
	compareQuadAndTriangles(ProblemType::PlaneStress, outputDir, "plane_stress");
	compareQuadAndTriangles(ProblemType::Axisymmetric, outputDir, "axisymmetric");
	compareHexAndTetrahedra(outputDir);
}
