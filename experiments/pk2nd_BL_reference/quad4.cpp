#include "element/quad4.h"

#include <cassert>
#include <numbers>

namespace {

// Parent-coordinate nodal values for the Quad4 node ordering.
constexpr double kXi[4]  = {-1.0, +1.0, +1.0, -1.0};
constexpr double kEta[4] = {-1.0, -1.0, +1.0, +1.0};

} // namespace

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
	double x = xi(0);
	double e = xi(1);
	for (int I = 0; I < 4; ++I) {
		N(I) = 0.25 * (1.0 + kXi[I] * x) * (1.0 + kEta[I] * e);
		dNdxi(I, 0) = 0.25 * kXi[I]  * (1.0 + kEta[I] * e);
		dNdxi(I, 1) = 0.25 * kEta[I] * (1.0 + kXi[I]  * x);
	}
}

void Quad4::computeInternalForce(
	const VectorXd& /*X0*/,
	const VectorXd& u,
	const MaterialModel& material,
	VectorXd& fIntLocal)
{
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
			// Central finite difference for the derivative; valid only
			// for hyperelastic materials (state not mutated by probe
			// calls). For history-dependent laws this loop would need
			// a state snapshot/restore mechanism.
			constexpr int maxIter = 30;
			constexpr double resTol = 1e-10;
			constexpr double h = 1e-6;
			double F33 = 1.0;
			for (int it = 0; it < maxIter; ++it) {
				F(2, 2) = F33;
				Matrix3d S = material.computeStressPk2nd(F, gp.state());
				double res = S(2, 2);
				if (std::abs(res) < resTol) break;
				F(2, 2) = F33 + h;
				double rPlus = material.computeStressPk2nd(F, gp.state())(2, 2);
				F(2, 2) = F33 - h;
				double rMinus = material.computeStressPk2nd(F, gp.state())(2, 2);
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

		// Material returns Pk2nd (Total Lagrangian, Wriggers 3.104).
		Matrix3d Pk2nd = material.computeStressPk2nd(F, gp.state());

		Eigen::Matrix<double, 8, 1> fGp;

		if (problemType_ == ProblemType::Axisymmetric) {
			// Axisymmetric Voigt: {rr, zz, theta-theta, rz}.
			// B_L is 4 x 8. Hoop row (Wriggers 4.116):
			//   delta E_theta-theta = F_33 * (N_I / X_1) * delta u_1^I.
			Eigen::Matrix<double, 4, 1> Svoigt;
			Svoigt << Pk2nd(0, 0), Pk2nd(1, 1), Pk2nd(2, 2), Pk2nd(0, 1);

			Eigen::Matrix<double, 4, 8> B_L =
				Eigen::Matrix<double, 4, 8>::Zero();
			const double F33 = F(2, 2);
			const NMat& Nvals = gp.N();
			for (int I = 0; I < 4; ++I) {
				double dN_dR = dNdX(I, 0);
				double dN_dZ = dNdX(I, 1);
				double N_I   = Nvals(I);
				for (int i = 0; i < 2; ++i) {
					double F_i1 = F(i, 0);
					double F_i2 = F(i, 1);
					int col = 2 * I + i;
					B_L(0, col) = F_i1 * dN_dR;
					B_L(1, col) = F_i2 * dN_dZ;
					if (i == 0) {
						B_L(2, col) = F33 * N_I / X1gp;
					}
					B_L(3, col) = F_i1 * dN_dZ + F_i2 * dN_dR;
				}
			}

			// Axisymmetric integration factor: dV_0 = 2*pi * X_1 dA_0
			// (Wriggers 4.117).
			const double axisymFactor = 2.0 * std::numbers::pi * X1gp;
			fGp = B_L.transpose() * Svoigt
				* (detJe * gp.weight() * axisymFactor);
		} else {
			// PlaneStrain / PlaneStress Voigt: {11, 22, 12}.
			Eigen::Vector3d Svoigt;
			Svoigt << Pk2nd(0, 0), Pk2nd(1, 1), Pk2nd(0, 1);

			Eigen::Matrix<double, 3, 8> B_L =
				Eigen::Matrix<double, 3, 8>::Zero();
			for (int I = 0; I < 4; ++I) {
				double dN_dX1 = dNdX(I, 0);
				double dN_dX2 = dNdX(I, 1);
				for (int i = 0; i < 2; ++i) {
					double F_i1 = F(i, 0);
					double F_i2 = F(i, 1);
					int col = 2 * I + i;
					B_L(0, col) = F_i1 * dN_dX1;
					B_L(1, col) = F_i2 * dN_dX2;
					B_L(2, col) = F_i1 * dN_dX2 + F_i2 * dN_dX1;
				}
			}

			fGp = B_L.transpose() * Svoigt * (detJe * gp.weight());
		}

		for (int i = 0; i < 8; ++i) {
			fIntLocal(i) += fGp(i);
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
	const VectorXd& u,
	const MaterialModel& material)
{
	// Same kinematic / constitutive pipeline as computeInternalForce; the
	// reference cache (dN/dX, det J_e, Xref) is shared. PlaneStress Newton
	// and the material call are still redone at snapshot time — the cache
	// only saves the reference-frame work.
	const auto& Xref = this->Xref();
	Eigen::Matrix<double, 4, 2> udisp;
	for (int I = 0; I < 4; ++I) {
		int nId = nodeIds_[I];
		udisp(I, 0) = u(2 * nId + 0);
		udisp(I, 1) = u(2 * nId + 1);
	}

	Matrix3d Tacc = Matrix3d::Zero();
	double   Wacc = 0.0;

	for (auto& gp : gaussPoints_) {
		const DnMat& dNdX = gp.dNdX();
		const double detJe = std::abs(gp.detJe());

		Matrix2d F2 = Matrix2d::Identity() + udisp.transpose() * dNdX;
		Matrix3d F = Matrix3d::Identity();
		F.block<2, 2>(0, 0) = F2;
		double X1gp = 0.0;

		switch (problemType_) {
		case ProblemType::PlaneStrain:
			break;
		case ProblemType::PlaneStress: {
			constexpr int maxIter = 30;
			constexpr double resTol = 1e-10;
			constexpr double h = 1e-6;
			double F33 = 1.0;
			for (int it = 0; it < maxIter; ++it) {
				F(2, 2) = F33;
				Matrix3d S = material.computeStressPk2nd(F, gp.state());
				double res = S(2, 2);
				if (std::abs(res) < resTol) break;
				F(2, 2) = F33 + h;
				double rPlus  = material.computeStressPk2nd(F, gp.state())(2, 2);
				F(2, 2) = F33 - h;
				double rMinus = material.computeStressPk2nd(F, gp.state())(2, 2);
				double deriv = (rPlus - rMinus) / (2.0 * h);
				assert(std::abs(deriv) > 1e-30
					&& "PlaneStress Newton (output probe): zero derivative");
				F33 -= res / deriv;
			}
			F(2, 2) = F33;
			break;
		}
		case ProblemType::Axisymmetric: {
			const NMat& Nvals = gp.N();
			double radialDispGp = 0.0;
			for (int I = 0; I < 4; ++I) {
				X1gp         += Nvals(I) * Xref (I, 0);
				radialDispGp += Nvals(I) * udisp(I, 0);
			}
			assert(X1gp > 0.0
				&& "Axisymmetric output probe: reference radius must be > 0");
			F(2, 2) = (X1gp + radialDispGp) / X1gp;
			break;
		}
		case ProblemType::ThreeDimensional:
			assert(false && "ThreeDimensional invalid for Quad4");
			break;
		}

		Matrix3d Pk2nd = material.computeStressPk2nd(F, gp.state());

		// Reference volume element (2*pi cancels in the mean for axisym).
		double dV0 = detJe * gp.weight();
		if (problemType_ == ProblemType::Axisymmetric) dV0 *= X1gp;

		// Push Pk2nd forward to Cauchy: T = (1/J) F Pk2nd F^T (Wriggers 3.83).
		double J = F.determinant();
		Matrix3d T = (1.0 / J) * F * Pk2nd * F.transpose();

		Tacc += T * dV0;
		Wacc += dV0;
	}
	assert(Wacc > 0.0
		&& "Quad4::computeAverageCauchyStress: zero reference volume");
	return Tacc / Wacc;
}

void Quad4::computeLumpedMass(
	const VectorXd& /*X0*/,
	double density,
	VectorXd& mLocal) const
{
	// HRZ lumping (Wriggers 4.61). Accumulate m_I = integral rho N_I^2 dV
	// and M_e = integral rho dV simultaneously; the axisymmetric 2*pi*X_1
	// factor lives inside dV so both integrals share the same weighting.
	// All reference-frame data (det J_e, Xref) comes from the cache.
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
