#include "element/tet4.h"

#include <cassert>
#include <cmath>
#include <stdexcept>

#include "material/oriented_stress.h"
#include "quadrature/quadrature_rules.h"
#include "surface/tri3_surface.h"

Tet4::Tet4(const std::array<int, 4>& nodeIds, ProblemType problemType)
	: Base(std::vector<int>(nodeIds.begin(), nodeIds.end()), quadratureTet1Pt()) {
	if (problemType != ProblemType::ThreeDimensional) {
		throw std::invalid_argument("Tet4: problem type does not match dimension");
	}
	initializeGaussPointShapeValues();
}

void Tet4::computeShape(
	const Vector3d& xi, NMat& N, DnMat& dNdxi) const {
	// Barycentric interpolation (Wriggers 4.42).
	N.tail<3>() = xi.head<3>();
	N(0) = 1.0 - N.tail<3>().sum();
	dNdxi.row(0).setConstant(-1.0);
	dNdxi.bottomRows<3>().setIdentity();
}

void Tet4::initializeReferenceCache(const VectorXd& X0) {
	const auto& ids = nodeIds();
	Eigen::Matrix<double, 3, 3> Je;
	for (int d = 0; d < 3; ++d) {
		Je.col(d) = X0.segment<3>(3 * ids[d + 1])
			- X0.segment<3>(3 * ids[0]);
	}
	const double detJe = Je.determinant();
	if (!std::isfinite(detJe) || detJe <= 0.0) {
		throw std::runtime_error(
			"Tet4: reference Jacobian must be finite and positive");
	}

	Base::initializeReferenceCache(X0);
	referenceVolume_ = detJe * gaussPoints().front().weight();
}

void Tet4::computeInternalForce(
	const VectorXd&, const VectorXd& u, double dt, VectorXd& fIntLocal) {
	assert(material_ && "Tet4: material not set");
	auto& gp = gaussPoints().front();
	XrefMat udisp;
	for (int a = 0; a < 4; ++a) {
		udisp.row(a) = u.segment<3>(3 * nodeIds()[a]).transpose();
	}

	// Total Lagrangian deformation gradient (Wriggers 3.6).
	const Matrix3d F = Matrix3d::Identity() + udisp.transpose() * gp.dNdX();

	const Matrix3d Pk2nd = computeStressPk2ndOriented(
		*material_, F, gp.state(), dt, gp.orientation());
	const Matrix3d Pk1st = F * Pk2nd;
	gp.state().T_cauchy = (Pk1st * F.transpose()) / F.determinant();

	const XrefMat force = referenceVolume_ * (gp.dNdX() * Pk1st.transpose());
	fIntLocal.resize(12);
	for (int a = 0; a < 4; ++a) {
		fIntLocal.segment<3>(3 * a) = force.row(a).transpose();
	}
}

void Tet4::computeLumpedMass(
	const VectorXd&, double density, VectorXd& mLocal) const {
	// With centroid quadrature every N_a is equal, so HRZ scaling
	// (Wriggers 4.61) divides the element mass equally among the nodes.
	mLocal.setConstant(12, density * referenceVolume_ / 4);
}

Matrix3d Tet4::computeAverageCauchyStress(const VectorXd&, const VectorXd&) {
	return gaussPointState(0).T_cauchy;
}

double Tet4::computeAverageOdqvist(const VectorXd&, const VectorXd&) {
	return gaussPointState(0).odqvist;
}

std::unique_ptr<SurfaceElement> Tet4::makeSurfaceElement(
	int localFaceId, const Quadrature& surfaceQuadrature) const {
	if (localFaceId < 0 || localFaceId >= numLocalFaces()) {
		throw std::out_of_range("Tet4: local face id out of range");
	}
	if (surfaceQuadrature.dim != 2) {
		throw std::invalid_argument("Tet4: wrong surface quadrature dimension");
	}
	const auto& nodes = nodeIds();
	const auto& face = FACE_NODES[localFaceId];
	const std::array<int, 3> ids{nodes[face[0]], nodes[face[1]], nodes[face[2]]};
	return std::make_unique<Tri3Surface>(ids, surfaceQuadrature);
}
