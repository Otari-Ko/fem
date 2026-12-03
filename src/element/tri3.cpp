#include "element/tri3.h"

#include <cassert>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "element/plane_stress.h"
#include "material/oriented_stress.h"
#include "quadrature/quadrature_rules.h"
#include "surface/line2_surface.h"
#include "surface/line2_surface_axisym.h"

Tri3::Tri3(const std::array<int, 3>& nodeIds, ProblemType problemType)
	: Base(std::vector<int>(nodeIds.begin(), nodeIds.end()), quadratureTri1Pt()),
	  problemType_(problemType) {
	if (problemType == ProblemType::ThreeDimensional) {
		throw std::invalid_argument("Tri3: problem type does not match dimension");
	}
	initializeGaussPointShapeValues();
}

void Tri3::computeShape(
	const Vector3d& xi, NMat& N, DnMat& dNdxi) const {
	// Barycentric interpolation (Wriggers 4.26).
	N.tail<2>() = xi.head<2>();
	N(0) = 1.0 - N.tail<2>().sum();
	dNdxi.row(0).setConstant(-1.0);
	dNdxi.bottomRows<2>().setIdentity();
}

void Tri3::initializeReferenceCache(const VectorXd& X0) {
	const auto& ids = nodeIds();
	Eigen::Matrix<double, 2, 2> Je;
	for (int d = 0; d < 2; ++d) {
		Je.col(d) = X0.segment<2>(2 * ids[d + 1])
			- X0.segment<2>(2 * ids[0]);
	}
	const double detJe = Je.determinant();
	if (!std::isfinite(detJe) || detJe <= 0.0) {
		throw std::runtime_error(
			"Tri3: reference Jacobian must be finite and positive");
	}

	Base::initializeReferenceCache(X0);
	referenceMeasure_ = detJe * gaussPoints().front().weight();
	referenceVolume_ = referenceMeasure_;
	if (problemType_ == ProblemType::Axisymmetric) {
		const auto radii = Xref().col(0);
		referenceRadius_ = radii.mean();
		if (radii.minCoeff() < 0.0 || referenceRadius_ <= 0.0) {
			throw std::runtime_error(
				"Tri3: axisymmetric reference radii must be nonnegative and "
				"the centroid radius must be positive");
		}
		referenceVolume_ *= 2.0 * std::numbers::pi * referenceRadius_;
	}
}

void Tri3::computeInternalForce(
	const VectorXd&, const VectorXd& u, double dt, VectorXd& fIntLocal) {
	assert(material_ && "Tri3: material not set");
	auto& gp = gaussPoints().front();
	XrefMat udisp;
	for (int a = 0; a < 3; ++a) {
		udisp.row(a) = u.segment<2>(2 * nodeIds()[a]).transpose();
	}

	// Total Lagrangian deformation gradient (Wriggers 3.6).
	Matrix3d F = Matrix3d::Identity();
	F.topLeftCorner<2, 2>() += udisp.transpose() * gp.dNdX();
	if (problemType_ == ProblemType::PlaneStress) {
		solvePlaneStressStretch(*material_, F, gp.state(), gp.orientation());
	} else if (problemType_ == ProblemType::Axisymmetric) {
		// Hoop stretch (Wriggers 4.114).
		F(2, 2) = 1.0 + gp.N().dot(udisp.col(0)) / referenceRadius_;
	}

	const Matrix3d Pk2nd = computeStressPk2ndOriented(
		*material_, F, gp.state(), dt, gp.orientation());
	const Matrix3d Pk1st = F * Pk2nd;
	gp.state().T_cauchy = (Pk1st * F.transpose()) / F.determinant();

	XrefMat force = referenceVolume_
		* (gp.dNdX() * Pk1st.topLeftCorner<2, 2>().transpose());
	if (problemType_ == ProblemType::Axisymmetric) {
		// The radius in the volume measure cancels the 1/R hoop derivative.
		force.col(0) += (2.0 * std::numbers::pi * referenceMeasure_
			* Pk1st(2, 2)) * gp.N();
	}
	fIntLocal.resize(6);
	for (int a = 0; a < 3; ++a) {
		fIntLocal.segment<2>(2 * a) = force.row(a).transpose();
	}
}

void Tri3::computeLumpedMass(
	const VectorXd&, double density, VectorXd& mLocal) const {
	// With centroid quadrature every N_a is equal, so HRZ scaling
	// (Wriggers 4.61) divides the element mass equally among the nodes.
	mLocal.setConstant(6, density * referenceVolume_ / 3);
}

Matrix3d Tri3::computeAverageCauchyStress(const VectorXd&, const VectorXd&) {
	return gaussPointState(0).T_cauchy;
}

double Tri3::computeAverageOdqvist(const VectorXd&, const VectorXd&) {
	return gaussPointState(0).odqvist;
}

std::unique_ptr<SurfaceElement> Tri3::makeSurfaceElement(
	int localFaceId, const Quadrature& surfaceQuadrature) const {
	if (localFaceId < 0 || localFaceId >= numLocalFaces()) {
		throw std::out_of_range("Tri3: local face id out of range");
	}
	if (surfaceQuadrature.dim != 1) {
		throw std::invalid_argument("Tri3: wrong surface quadrature dimension");
	}
	const auto& nodes = nodeIds();
	const auto& edge = EDGE_NODES[localFaceId];
	const std::array<int, 2> ids{nodes[edge[0]], nodes[edge[1]]};
	if (problemType_ == ProblemType::Axisymmetric) {
		return std::make_unique<Line2SurfaceAxisym>(ids, surfaceQuadrature);
	}
	return std::make_unique<Line2Surface>(ids, surfaceQuadrature);
}
