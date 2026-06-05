#include "element/hex8.h"

#include <cassert>

namespace {

// Parent-coordinate nodal values for the Hex8 node ordering (VTK type 12).
constexpr double kXi[8]   = {-1, +1, +1, -1, -1, +1, +1, -1};
constexpr double kEta[8]  = {-1, -1, +1, +1, -1, -1, +1, +1};
constexpr double kZeta[8] = {-1, -1, -1, -1, +1, +1, +1, +1};

} // namespace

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
	double x = xi(0);
	double e = xi(1);
	double z = xi(2);
	for (int I = 0; I < 8; ++I) {
		double a = 1.0 + kXi[I]   * x;
		double b = 1.0 + kEta[I]  * e;
		double c = 1.0 + kZeta[I] * z;
		N(I) = 0.125 * a * b * c;
		dNdxi(I, 0) = 0.125 * kXi[I]   * b * c;
		dNdxi(I, 1) = 0.125 * kEta[I]  * a * c;
		dNdxi(I, 2) = 0.125 * kZeta[I] * a * b;
	}
}

void Hex8::computeInternalForce(
	const VectorXd& /*X0*/,
	const VectorXd& u,
	const MaterialModel& material,
	VectorXd& fIntLocal)
{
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

		// Material returns Pk2nd (Total Lagrangian, Wriggers 3.104).
		Matrix3d Pk2nd = material.computeStressPk2nd(F, gp.state());

		// Pk2nd in Voigt form (3D): rows {11, 22, 33, 12, 23, 13}.
		Eigen::Matrix<double, 6, 1> Pk2ndVoigt;
		Pk2ndVoigt << Pk2nd(0, 0), Pk2nd(1, 1), Pk2nd(2, 2),
		              Pk2nd(0, 1), Pk2nd(1, 2), Pk2nd(0, 2);

		// Total Lagrangian B_L (6 x 24). See Wriggers Ch.4 / Bathe 6.82.
		Eigen::Matrix<double, 6, 24> B_L = Eigen::Matrix<double, 6, 24>::Zero();
		for (int I = 0; I < 8; ++I) {
			double dN_dX1 = dNdX(I, 0);
			double dN_dX2 = dNdX(I, 1);
			double dN_dX3 = dNdX(I, 2);
			for (int i = 0; i < 3; ++i) {
				double F_i1 = F(i, 0);
				double F_i2 = F(i, 1);
				double F_i3 = F(i, 2);
				int col = 3 * I + i;
				B_L(0, col) = F_i1 * dN_dX1;
				B_L(1, col) = F_i2 * dN_dX2;
				B_L(2, col) = F_i3 * dN_dX3;
				B_L(3, col) = F_i1 * dN_dX2 + F_i2 * dN_dX1;
				B_L(4, col) = F_i2 * dN_dX3 + F_i3 * dN_dX2;
				B_L(5, col) = F_i1 * dN_dX3 + F_i3 * dN_dX1;
			}
		}

		// Accumulate f_int (Total Lagrangian, Wriggers 4.97).
		Eigen::Matrix<double, 24, 1> fGp =
			B_L.transpose() * Pk2ndVoigt * (detJe * gp.weight());
		for (int i = 0; i < 24; ++i) {
			fIntLocal(i) += fGp(i);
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
	const VectorXd& u,
	const MaterialModel& material)
{
	// F = I + Grad u only needs the nodal displacement matrix; Hex8 has
	// neither axisymmetric kinematics nor hourglass on this path, so
	// Xref is not used here.
	Eigen::Matrix<double, 8, 3> udisp;
	for (int I = 0; I < 8; ++I) {
		int nId = nodeIds_[I];
		udisp(I, 0) = u(3 * nId + 0);
		udisp(I, 1) = u(3 * nId + 1);
		udisp(I, 2) = u(3 * nId + 2);
	}

	Matrix3d Tacc = Matrix3d::Zero();
	double   Wacc = 0.0;

	for (auto& gp : gaussPoints_) {
		const DnMat& dNdX = gp.dNdX();
		const double detJe = std::abs(gp.detJe());

		Matrix3d F = Matrix3d::Identity() + udisp.transpose() * dNdX;

		Matrix3d Pk2nd = material.computeStressPk2nd(F, gp.state());

		double dV0 = detJe * gp.weight();
		double J = F.determinant();
		Matrix3d T = (1.0 / J) * F * Pk2nd * F.transpose();

		Tacc += T * dV0;
		Wacc += dV0;
	}
	assert(Wacc > 0.0
		&& "Hex8::computeAverageCauchyStress: zero reference volume");
	return Tacc / Wacc;
}

void Hex8::computeLumpedMass(
	const VectorXd& /*X0*/,
	double density,
	VectorXd& mLocal) const
{
	// HRZ lumping (Wriggers 4.61). All reference-frame data (det J_e)
	// comes from the cache.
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
