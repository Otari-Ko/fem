#include "element/quad4.h"

#include <cassert>
#include <numbers>
#include <stdexcept>

#include "element/shape_functions.h"
#include "material/oriented_stress.h"
#include "surface/line2_surface.h"
#include "surface/line2_surface_axisym.h"

Quad4::Quad4(
	const std::array<int, 4>& nodeIds,
	const Quadrature& quadrature,
	ProblemType problemType,
	double hourglassStiffness)
	: ElementBase<4, 2>(
		std::vector<int>(nodeIds.begin(), nodeIds.end()),
		quadrature),
	  problemType_(problemType)
{
	initializeGaussPointShapeValues();

	assert(problemType_ != ProblemType::ThreeDimensional
		&& "Quad4 is 2D; use Hex8 for ThreeDimensional");

	assert(hourglassStiffness >= 0.0
		&& "hourglassStiffness must be non-negative");
	assert((hourglassStiffness == 0.0 || gaussPoints_.size() == 1)
		&& "hourglass stabilization only applies to 1-point integration");

	if (hourglassStiffness > 0.0) {
		hourglassStab_ = std::make_unique<HourglassGanzenmueller<2, 4>>(
			hourglassStiffness);
	}
}

void Quad4::computeShape(
	const Vector3d& xi,
	NMat& N,
	DnMat& dNdxi) const
{
	shapes::quad4Bilinear(xi(0), xi(1), N, dNdxi);
}

void Quad4::computeInternalForce(
	const VectorXd& /*X0*/,
	const VectorXd& u,
	double dt,
	VectorXd& fIntLocal)
{
	assert(material_ && "Quad4::computeInternalForce: material not set");
	MaterialModel& material = *material_;
	fIntLocal = VectorXd::Zero(8);

	// Reference coordinates Xref are cached in ElementBase (constant under
	// the Total Lagrangian invariant). Only the nodal displacement matrix
	// udisp needs to be extracted from the global vector u each call.
	const auto& Xref = this->Xref();
	Eigen::Matrix<double, 4, 2> udisp;
	for (int I = 0; I < 4; ++I) {
		int nId = nodeIds_[I];
		udisp(I, 0) = u(2 * nId + 0);
		udisp(I, 1) = u(2 * nId + 1);
	}

	// In-plane F at the element center for hourglass stabilization
	// (Ganzenmueller predicts nodal positions from it). For 1-point
	// integration it coincides with the single GP's F. Unused for
	// multi-point (the stabilizer is null then).
	Matrix2d F_center_2D = Matrix2d::Identity();

	for (auto& gp : gaussPoints_) {
		// Reference cache: dN/dX (fixed-size 4x2) and det J_e. Both filled
		// once by ElementBase::initializeReferenceCache; constant under
		// the Total Lagrangian invariant.
		const DnMat& dNdX = gp.dNdX();
		const double detJe = gp.detJe();

		// Local material-axis triad at this GP (empty => global frame). Used
		// to wrap every material query below so the plane-stress F33 Newton
		// solve and the committing stress evaluation share one frame.
		const std::optional<Matrix3d>& Q = gp.orientation();

		// Planar deformation gradient via F = I + Grad u (Wriggers 3.6,
		// with Grad u = u_node^T dN/dX). Algebraically equivalent to
		// F = j_e J_e^{-1} but avoids cancellation at small displacements.
		Matrix2d F2 = Matrix2d::Identity() + udisp.transpose() * dNdX;
		F_center_2D = F2;

		// Expand F from 2x2 to the 3x3 tensor the material needs. F_33
		// depends on the kinematic assumption.
		Matrix3d F = Matrix3d::Identity();
		F.block<2, 2>(0, 0) = F2;

		// Reference radius at this GP — only meaningful for Axisymmetric.
		double X1gp = 0.0;

		switch (problemType_) {
		case ProblemType::PlaneStrain:
			// F_33 = 1 (Wriggers p.131). Already set by Identity().
			break;
		case ProblemType::PlaneStress: {
			// Solve Pk2nd_33(F) = 0 for F_33 by Newton iteration.
			// Central finite difference for the derivative. All inner
			// material calls go through computeStressPk2ndProbe so per-GP
			// history is type-safely not advanced — true even for damage
			// laws that depend on max-history strain (where the dt=0
			// trick from the old code path was insufficient).
			constexpr int maxIter = 30;
			constexpr double resTol = 1e-10;
			constexpr double h = 1e-6;
			double F33 = 1.0;
			for (int it = 0; it < maxIter; ++it) {
				F(2, 2) = F33;
				// The traction-free condition is on the GLOBAL Pk2nd_33, so
				// the probe stress is rotated back to global before reading
				// (2,2) (no-op when Q is empty).
				Matrix3d S = computeStressPk2ndProbeOriented(
					material, F, gp.state(), Q);
				double res = S(2, 2);
				if (std::abs(res) < resTol) break;
				F(2, 2) = F33 + h;
				double rPlus = computeStressPk2ndProbeOriented(
					material, F, gp.state(), Q)(2, 2);
				F(2, 2) = F33 - h;
				double rMinus = computeStressPk2ndProbeOriented(
					material, F, gp.state(), Q)(2, 2);
				double deriv = (rPlus - rMinus) / (2.0 * h);
				assert(std::abs(deriv) > 1e-30
					&& "PlaneStress Newton: zero derivative");
				F33 -= res / deriv;
			}
			F(2, 2) = F33;
			break;
		}
		case ProblemType::Axisymmetric: {
			// Hoop stretch F_33 = x_1 / X_1 at the Gauss point
			// (Wriggers 4.114). Reference radius X_1 = sum_I N_I X_1^I and
			// the radial displacement u_1 = sum_I N_I u_1^I are
			// interpolated from the cached shape functions; deformed
			// radius is x_1 = X_1 + u_1.
			const NMat& Nvals = gp.N();
			double radialDispGp = 0.0;
			for (int I = 0; I < 4; ++I) {
				X1gp         += Nvals(I) * Xref (I, 0);
				radialDispGp += Nvals(I) * udisp(I, 0);
			}
			assert(X1gp > 0.0
				&& "Axisymmetric: reference radius at GP must be > 0 "
				   "(element cannot touch the symmetry axis)");
			F(2, 2) = (X1gp + radialDispGp) / X1gp;
			break;
		}
		case ProblemType::ThreeDimensional:
			assert(false && "ThreeDimensional is invalid for Quad4");
			break;
		}

		// Material returns Pk2nd (Total Lagrangian, Wriggers 3.104). This
		// is the committing call for the step — `dt` advances ivars in
		// rate-dependent / history-dependent laws. With a local triad Q the
		// law is evaluated in the material frame (F_loc = Q^T F Q) and
		// Pk2nd rotated back; without one this is the plain global call.
		Matrix3d Pk2nd = computeStressPk2ndOriented(
			material, F, gp.state(), dt, Q);

		// First Piola-Kirchhoff: P = F * S (Wriggers 3.83). Replaces the
		// Voigt + B_L assembly with a direct tensor contraction below.
		Matrix3d Pk1st = F * Pk2nd;

		// Cache Cauchy T at this GP for downstream snapshot output
		// (CauchyStressField, VonMisesField, computeAverageCauchyStress).
		// T = (1/J) F Pk2nd F^T, Wriggers (3.83). Computed here — where F,
		// Pk2nd and J are already on hand — instead of being re-derived at
		// output time via a probe call that would otherwise risk evolving
		// internal variables a second time for the same step.
		gp.state().T_cauchy = (F * Pk2nd * F.transpose()) / F.determinant();

		// Reference-volume integration weight at this GP. Axisymmetric adds
		// the 2*pi*X_1 multiplier (Wriggers 4.117); for PlaneStrain /
		// PlaneStress the unit-thickness convention gives a multiplier of 1.
		double weightRef = detJe * gp.weight();
		if (problemType_ == ProblemType::Axisymmetric) {
			weightRef *= 2.0 * std::numbers::pi * X1gp;
		}

		// In-plane internal force: f^A_i = sum_J P_{iJ} * dN_A/dX_J * dV_0
		// (i, J in {1, 2}). Single matrix product over all 4 nodes — no
		// Voigt, no B_L. Result fGpMat has shape (NumNodes x Dim).
		const Eigen::Matrix<double, 2, 2> Pk1stInPlane =
			Pk1st.block<2, 2>(0, 0);
		Eigen::Matrix<double, 4, 2> fGpMat =
			(dNdX * Pk1stInPlane.transpose()) * weightRef;

		if (problemType_ == ProblemType::Axisymmetric) {
			// Hoop contribution from delta F_33 = N_A/X_1 * delta u_1^A
			// (Wriggers 4.114). Together with dV_0 = 2*pi*X_1 dA_0 the
			// X_1 cancels: f^A_1 += int P_33 * N_A * 2*pi * detJe * w.
			const NMat& Nvals = gp.N();
			const double hoopWeight =
				Pk1st(2, 2) * 2.0 * std::numbers::pi * detJe * gp.weight();
			for (int A = 0; A < 4; ++A) {
				fGpMat(A, 0) += Nvals(A) * hoopWeight;
			}
		}

		// Scatter (NumNodes x Dim) -> flat fIntLocal indexed as 2*A + i.
		for (int A = 0; A < 4; ++A) {
			fIntLocal(2 * A + 0) += fGpMat(A, 0);
			fIntLocal(2 * A + 1) += fGpMat(A, 1);
		}
	}

	// Hourglass stabilization: only active with reduced (1-point)
	// integration. xcur is materialized only here because nothing else
	// in this function consumes it.
	if (hourglassStab_) {
		const Eigen::Matrix<double, 4, 2> xcur = Xref + udisp;
		auto fHg = hourglassStab_->computeContribution(Xref, xcur, F_center_2D);
		for (int i = 0; i < 8; ++i) {
			fIntLocal(i) += fHg(i);
		}
	}
}

Matrix3d Quad4::computeAverageCauchyStress(
	const VectorXd& /*X0*/,
	const VectorXd& u)
{
	// Volume-weighted average of the per-GP Cauchy cache. The cache is
	// written by computeInternalForce at the same moment the material law
	// was queried — no material call, no F recomputation, no probe path
	// here. Output and time-step share one stress evaluation per GP per
	// step (see GaussPoint / MaterialState::T_cauchy).
	//
	// Axisymmetric: the 2*pi cancels in the mean (it appears in both Tacc's
	// dV0 factor and in Wacc), so dV0 = detJe * w * X1gp suffices; we use
	// detJe * w * X1gp here directly without the 2*pi to keep the arithmetic
	// tight.
	const auto& Xref = this->Xref();

	Matrix3d Tacc = Matrix3d::Zero();
	double   Wacc = 0.0;

	for (auto& gp : gaussPoints_) {
		double dV0 = std::abs(gp.detJe()) * gp.weight();
		if (problemType_ == ProblemType::Axisymmetric) {
			const NMat& Nvals = gp.N();
			double X1gp = 0.0;
			for (int I = 0; I < 4; ++I) {
				X1gp += Nvals(I) * Xref(I, 0);
			}
			assert(X1gp > 0.0
				&& "Axisymmetric: reference radius at GP must be > 0");
			dV0 *= X1gp;
		}

		Tacc += gp.state().T_cauchy * dV0;
		Wacc += dV0;

		// `u` is no longer needed here — kinematics are baked into the cache.
		(void)u;
	}
	assert(Wacc > 0.0
		&& "Quad4::computeAverageCauchyStress: zero reference volume");
	return Tacc / Wacc;
}

double Quad4::computeAverageOdqvist(
	const VectorXd& /*X0*/,
	const VectorXd& /*u*/)
{
	// Same dV0 weighting as computeAverageCauchyStress (drop the 2*pi for
	// axisymmetric since it cancels in the ratio). Reads MaterialState::odqvist
	// populated by the material during computeInternalForce.
	const auto& Xref = this->Xref();

	double Kacc = 0.0;
	double Wacc = 0.0;

	for (auto& gp : gaussPoints_) {
		double dV0 = std::abs(gp.detJe()) * gp.weight();
		if (problemType_ == ProblemType::Axisymmetric) {
			const NMat& Nvals = gp.N();
			double X1gp = 0.0;
			for (int I = 0; I < 4; ++I) {
				X1gp += Nvals(I) * Xref(I, 0);
			}
			assert(X1gp > 0.0
				&& "Axisymmetric: reference radius at GP must be > 0");
			dV0 *= X1gp;
		}

		Kacc += gp.state().odqvist * dV0;
		Wacc += dV0;
	}
	assert(Wacc > 0.0
		&& "Quad4::computeAverageOdqvist: zero reference volume");
	return Kacc / Wacc;
}

void Quad4::computeLumpedMass(
	const VectorXd& /*X0*/,
	double density,
	VectorXd& mLocal) const
{
	// HRZ lumping (Wriggers 4.61). Accumulate m_I = integral rho N_I^2 dV
	// and M_e = integral rho dV simultaneously; the axisymmetric 2*pi*X_1
	// factor lives inside dV so both integrals share the same weighting.
	// Reference-frame data (det J_e, Xref) comes from the per-GP cache;
	// density is supplied by the caller (Mesh-level scalar).
	const auto& Xref = this->Xref();

	Eigen::Matrix<double, 4, 1> diagMCons = Eigen::Matrix<double, 4, 1>::Zero();
	double Me = 0.0;
	for (const auto& gp : gaussPoints_) {
		double dV = std::abs(gp.detJe()) * gp.weight();
		const NMat& Nvals = gp.N();
		if (problemType_ == ProblemType::Axisymmetric) {
			double X1gp = 0.0;
			for (int I = 0; I < 4; ++I) {
				X1gp += Nvals(I) * Xref(I, 0);
			}
			dV *= 2.0 * std::numbers::pi * X1gp;
		}
		for (int I = 0; I < 4; ++I) {
			diagMCons(I) += density * Nvals(I) * Nvals(I) * dV;
		}
		Me += density * dV;
	}

	double sumDiag = diagMCons.sum();
	assert(sumDiag > 0.0 && "Quad4::computeLumpedMass: zero diagonal sum");
	double theta = Me / sumDiag;

	mLocal.resize(8);
	for (int I = 0; I < 4; ++I) {
		double mI = theta * diagMCons(I);
		mLocal(2 * I + 0) = mI;
		mLocal(2 * I + 1) = mI;
	}
}

// Surface fabric: build a Line2Surface for one of the four edges. Pulls the
// edge's two global node ids from this element's nodeIds() in the order
// dictated by EDGE_NODES — the order expected by Line2Surface for an outward
// (t_y, -t_x) normal.
std::unique_ptr<SurfaceElement> Quad4::makeSurfaceElement(
	int localFaceId,
	const Quadrature& surfaceQuadrature) const
{
	if (localFaceId < 0 || localFaceId >= NumLocalFaces) {
		throw std::out_of_range(
			"Quad4::makeSurfaceElement: localFaceId out of range");
	}
	if (surfaceQuadrature.dim != 1) {
		throw std::invalid_argument(
			"Quad4::makeSurfaceElement: surfaceQuadrature.dim must be 1 "
			"(parametric dimension of an edge)");
	}

	const auto& localIds = EDGE_NODES[localFaceId];
	const std::array<int, 2> globalIds{
		nodeIds_[localIds[0]],
		nodeIds_[localIds[1]],
	};
	if (problemType_ == ProblemType::Axisymmetric) {
		// Axisymmetric pressure: same parametric topology as Line2Surface
		// but the integrand carries the 2*pi*x_1 factor required to match
		// the volume element's 2*pi*X_1 weighting (Wriggers 4.117). The
		// follower variant uses the CURRENT radius x_1 rather than X_1.
		return std::make_unique<Line2SurfaceAxisym>(
			globalIds, surfaceQuadrature);
	}
	return std::make_unique<Line2Surface>(globalIds, surfaceQuadrature);
}

// Reference-config sanity check (Iter 3 plan): for every edge, the outward
// normal evaluated at the edge midpoint must point AWAY from the element
// centroid. Catches a misordered EDGE_NODES table or a Quad4 input list with
// reversed (negative-jacobian) winding.
//
// The outward normal computed by Line2Surface at a point is
//   n_out = ( t_y, -t_x ),    t = sum_A dN_A/dxi * x_A.
// For a straight edge with the two-node Line2 shape this simplifies to
// t = 0.5 * (x_1 - x_0), which we evaluate directly here without instantiating
// a full Line2Surface (this runs at every Mesh build, must stay light).
void Quad4::initializeReferenceCache(const VectorXd& X0)
{
	ElementBase<4, 2>::initializeReferenceCache(X0);

	// Element centroid in the reference configuration.
	const Eigen::Vector2d cElem = Xref_.colwise().mean().transpose();

	for (int e = 0; e < NumLocalFaces; ++e) {
		const auto& localIds = EDGE_NODES[e];
		const Eigen::Vector2d x0 = Xref_.row(localIds[0]).transpose();
		const Eigen::Vector2d x1 = Xref_.row(localIds[1]).transpose();

		const Eigen::Vector2d t = 0.5 * (x1 - x0);
		const Eigen::Vector2d nOut(t(1), -t(0));

		const Eigen::Vector2d eMid = 0.5 * (x0 + x1);
		const Eigen::Vector2d outwardCheck = eMid - cElem;

		if (nOut.dot(outwardCheck) <= 0.0) {
			throw std::runtime_error(
				"Quad4::initializeReferenceCache: edge " + std::to_string(e)
				+ " yields an inward normal — node ordering is reversed or "
				"the EDGE_NODES table is out of sync with the shape "
				"convention.");
		}
	}
}
