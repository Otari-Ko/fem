#include "element/hex8.h"

#include <cassert>
#include <stdexcept>

#include "element/shape_functions.h"
#include "material/oriented_stress.h"
#include "surface/quad4_surface.h"

Hex8::Hex8(
	const std::array<int, 8>& nodeIds,
	const Quadrature& quadrature,
	double hourglassStiffness)
	: ElementBase<8, 3>(
		std::vector<int>(nodeIds.begin(), nodeIds.end()),
		quadrature)
{
	initializeGaussPointShapeValues();

	assert(hourglassStiffness >= 0.0
		&& "hourglassStiffness must be non-negative");
	assert((hourglassStiffness == 0.0 || gaussPoints_.size() == 1)
		&& "hourglass stabilization only applies to 1-point integration");

	if (hourglassStiffness > 0.0) {
		hourglassStab_ = std::make_unique<HourglassGanzenmueller<3, 8>>(
			hourglassStiffness);
	}
}

void Hex8::computeShape(
	const Vector3d& xi,
	NMat& N,
	DnMat& dNdxi) const
{
	shapes::hex8Trilinear(xi(0), xi(1), xi(2), N, dNdxi);
}

void Hex8::computeInternalForce(
	const VectorXd& /*X0*/,
	const VectorXd& u,
	double dt,
	VectorXd& fIntLocal)
{
	assert(material_ && "Hex8::computeInternalForce: material not set");
	MaterialModel& material = *material_;
	fIntLocal = VectorXd::Zero(24);

	// Reference coordinates Xref are cached in ElementBase. udisp is read
	// straight from the global mesh vector u — no roundtrip through xcur.
	const auto& Xref = this->Xref();
	Eigen::Matrix<double, 8, 3> udisp;
	for (int I = 0; I < 8; ++I) {
		int nId = nodeIds_[I];
		udisp(I, 0) = u(3 * nId + 0);
		udisp(I, 1) = u(3 * nId + 1);
		udisp(I, 2) = u(3 * nId + 2);
	}

	// F at the element center: needed for hourglass stabilization when
	// the element uses 1-point integration.
	Matrix3d F_center = Matrix3d::Identity();

	for (auto& gp : gaussPoints_) {
		const DnMat& dNdX = gp.dNdX();
		const double detJe = gp.detJe();

		// F = I + Grad u (Wriggers 3.6, with Grad u = u_node^T dN/dX).
		Matrix3d F = Matrix3d::Identity() + udisp.transpose() * dNdX;
		F_center = F;

		// Material returns Pk2nd (Total Lagrangian, Wriggers 3.104). This is
		// the committing call for the step — `dt` advances ivars in rate-
		// dependent / history-dependent laws. If the GP carries a local
		// material-axis triad Q, the law is evaluated in that frame
		// (F_loc = Q^T F Q) and Pk2nd rotated back to global; otherwise this
		// is the plain global-frame call (gp.orientation() empty).
		Matrix3d Pk2nd = computeStressPk2ndOriented(
			material, F, gp.state(), dt, gp.orientation());

		// First Piola-Kirchhoff: P = F * S (Wriggers 3.83). The internal
		// force then follows directly from the principle of virtual work
		// f^A_i = int P_{iJ} * dN_A/dX_J * dV_0 — a single dNdX * Pk1st^T
		// matrix product replaces the 6x24 Voigt-B_L assembly.
		Matrix3d Pk1st = F * Pk2nd;

		// Cache Cauchy T at this GP for downstream snapshot output
		// (CauchyStressField, VonMisesField, computeAverageCauchyStress).
		// T = (1/J) F Pk2nd F^T, Wriggers (3.83). Computed here — where F,
		// Pk2nd and J are already on hand — instead of being re-derived at
		// output time via a probe call that would otherwise risk evolving
		// internal variables a second time for the same step.
		gp.state().T_cauchy = (F * Pk2nd * F.transpose()) / F.determinant();

		const double weightRef = detJe * gp.weight();
		Eigen::Matrix<double, 8, 3> fGpMat =
			(dNdX * Pk1st.transpose()) * weightRef;

		// Scatter (NumNodes x Dim) -> flat fIntLocal indexed as 3*A + i.
		for (int A = 0; A < 8; ++A) {
			fIntLocal(3 * A + 0) += fGpMat(A, 0);
			fIntLocal(3 * A + 1) += fGpMat(A, 1);
			fIntLocal(3 * A + 2) += fGpMat(A, 2);
		}
	}

	// Hourglass stabilization: only active with reduced (1-point)
	// integration. xcur is materialized only here because nothing else
	// in this function consumes it.
	if (hourglassStab_) {
		const Eigen::Matrix<double, 8, 3> xcur = Xref + udisp;
		auto fHg = hourglassStab_->computeContribution(Xref, xcur, F_center);
		for (int i = 0; i < 24; ++i) {
			fIntLocal(i) += fHg(i);
		}
	}
}

Matrix3d Hex8::computeAverageCauchyStress(
	const VectorXd& /*X0*/,
	const VectorXd& u)
{
	// Volume-weighted average of the per-GP Cauchy cache. The cache is
	// written by computeInternalForce at the same moment the material law
	// was queried — no material call, no F recomputation, no probe path
	// here. Output and time-step share one stress evaluation per GP per step
	// (see GaussPoint / MaterialState::T_cauchy).
	(void)u;

	Matrix3d Tacc = Matrix3d::Zero();
	double   Wacc = 0.0;

	for (auto& gp : gaussPoints_) {
		const double dV0 = std::abs(gp.detJe()) * gp.weight();
		Tacc += gp.state().T_cauchy * dV0;
		Wacc += dV0;
	}
	assert(Wacc > 0.0
		&& "Hex8::computeAverageCauchyStress: zero reference volume");
	return Tacc / Wacc;
}

double Hex8::computeAverageOdqvist(
	const VectorXd& /*X0*/,
	const VectorXd& /*u*/)
{
	// Pure cache read of MaterialState::odqvist, same dV0 weighting as
	// computeAverageCauchyStress.
	double Kacc = 0.0;
	double Wacc = 0.0;

	for (auto& gp : gaussPoints_) {
		const double dV0 = std::abs(gp.detJe()) * gp.weight();
		Kacc += gp.state().odqvist * dV0;
		Wacc += dV0;
	}
	assert(Wacc > 0.0
		&& "Hex8::computeAverageOdqvist: zero reference volume");
	return Kacc / Wacc;
}

void Hex8::computeLumpedMass(
	const VectorXd& /*X0*/,
	double density,
	VectorXd& mLocal) const
{
	// HRZ lumping (Wriggers 4.61). Density is supplied by the caller
	// (Mesh-level scalar); reference-frame data comes from the per-GP cache.
	Eigen::Matrix<double, 8, 1> diagMCons = Eigen::Matrix<double, 8, 1>::Zero();
	double Me = 0.0;
	for (const auto& gp : gaussPoints_) {
		double dV = std::abs(gp.detJe()) * gp.weight();
		const NMat& Nvals = gp.N();
		for (int I = 0; I < 8; ++I) {
			diagMCons(I) += density * Nvals(I) * Nvals(I) * dV;
		}
		Me += density * dV;
	}

	double sumDiag = diagMCons.sum();
	assert(sumDiag > 0.0 && "Hex8::computeLumpedMass: zero diagonal sum");
	double theta = Me / sumDiag;

	mLocal.resize(24);
	for (int I = 0; I < 8; ++I) {
		double mI = theta * diagMCons(I);
		mLocal(3 * I + 0) = mI;
		mLocal(3 * I + 1) = mI;
		mLocal(3 * I + 2) = mI;
	}
}

// Surface fabric: build a Quad4Surface for one of the six faces. Pulls the
// face's four global node ids from this element's nodeIds() in the order
// FACE_NODES[localFaceId], i.e. so that Quad4Surface's cross product
// (Wriggers 4.136) produces the OUTWARD normal.
std::unique_ptr<SurfaceElement> Hex8::makeSurfaceElement(
	int localFaceId,
	const Quadrature& surfaceQuadrature) const
{
	if (localFaceId < 0 || localFaceId >= NumLocalFaces) {
		throw std::out_of_range(
			"Hex8::makeSurfaceElement: localFaceId out of range");
	}
	if (surfaceQuadrature.dim != 2) {
		throw std::invalid_argument(
			"Hex8::makeSurfaceElement: surfaceQuadrature.dim must be 2 "
			"(parametric dimension of a face)");
	}

	const auto& localIds = FACE_NODES[localFaceId];
	const std::array<int, 4> globalIds{
		nodeIds_[localIds[0]],
		nodeIds_[localIds[1]],
		nodeIds_[localIds[2]],
		nodeIds_[localIds[3]],
	};
	return std::make_unique<Quad4Surface>(globalIds, surfaceQuadrature);
}

// Reference-config sanity check: for each face, the outward normal in the
// reference configuration must point AWAY from the element centroid. The
// outward normal at the face centroid is computed from the four corners
// (without instantiating Quad4Surface, to keep this lightweight at every
// Mesh build) using the same rule as Quad4Surface:
//
//   phi,xi  = 0.25 * ( (x1 - x0) + (x2 - x3) )
//   phi,eta = 0.25 * ( (x3 - x0) + (x2 - x1) )
//   n_out   = phi,xi  x  phi,eta.
//
// On a flat parallelogram these reduce to phi,xi = (x1-x0)/2 etc., but the
// general bilinear form above is exact for the centroid of any (possibly
// distorted) Quad4 face.
void Hex8::initializeReferenceCache(const VectorXd& X0)
{
	ElementBase<8, 3>::initializeReferenceCache(X0);

	const Eigen::Vector3d cElem = Xref_.colwise().mean().transpose();

	for (int f = 0; f < NumLocalFaces; ++f) {
		const auto& localIds = FACE_NODES[f];
		const Eigen::Vector3d x0 = Xref_.row(localIds[0]).transpose();
		const Eigen::Vector3d x1 = Xref_.row(localIds[1]).transpose();
		const Eigen::Vector3d x2 = Xref_.row(localIds[2]).transpose();
		const Eigen::Vector3d x3 = Xref_.row(localIds[3]).transpose();

		const Eigen::Vector3d phi_xi  = 0.25 * ((x1 - x0) + (x2 - x3));
		const Eigen::Vector3d phi_eta = 0.25 * ((x3 - x0) + (x2 - x1));
		const Eigen::Vector3d nOut    = phi_xi.cross(phi_eta);

		const Eigen::Vector3d fCenter = 0.25 * (x0 + x1 + x2 + x3);
		const Eigen::Vector3d outwardCheck = fCenter - cElem;

		if (nOut.dot(outwardCheck) <= 0.0) {
			throw std::runtime_error(
				"Hex8::initializeReferenceCache: face " + std::to_string(f)
				+ " yields an inward normal — node ordering is reversed or "
				"the FACE_NODES table is out of sync with the shape "
				"convention.");
		}
	}
}
