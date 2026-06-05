#include "element/hex8.h"

namespace {

// Parent-coordinate nodal values for the Hex8 node ordering (VTK type 12).
constexpr double kXi[8]   = {-1, +1, +1, -1, -1, +1, +1, -1};
constexpr double kEta[8]  = {-1, -1, +1, +1, -1, -1, +1, +1};
constexpr double kZeta[8] = {-1, -1, -1, -1, +1, +1, +1, +1};

} // namespace

Hex8::Hex8(
	const std::array<int, 8>& nodeIds,
	const Quadrature& quadrature)
	: Element(
		/*numNodes=*/8,
		/*dim=*/3,
		std::vector<int>(nodeIds.begin(), nodeIds.end()),
		quadrature)
{
	initializeGaussPointShapeValues();
}

void Hex8::evalShapeFunctions(
	const Vector3d& xi,
	VectorXd& N,
	MatrixXd& dNdxi) const
{
	double x = xi(0);
	double e = xi(1);
	double z = xi(2);

	N.resize(8);
	dNdxi.resize(8, 3);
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
	const VectorXd& X0,
	const VectorXd& u,
	const MaterialModel& material,
	VectorXd& fIntLocal)
{
	fIntLocal = VectorXd::Zero(24);

	Eigen::Matrix<double, 8, 3> Xref;
	Eigen::Matrix<double, 8, 3> xcur;
	for (int I = 0; I < 8; ++I) {
		int nId = nodeIds_[I];
		Xref(I, 0) = X0(3 * nId + 0);
		Xref(I, 1) = X0(3 * nId + 1);
		Xref(I, 2) = X0(3 * nId + 2);
		xcur(I, 0) = Xref(I, 0) + u(3 * nId + 0);
		xcur(I, 1) = Xref(I, 1) + u(3 * nId + 1);
		xcur(I, 2) = Xref(I, 2) + u(3 * nId + 2);
	}

	for (auto& gp : gaussPoints_) {
		const MatrixXd& dNdxi = gp.dNdxi();

		// Reference Jacobian J_e = X_ref^T dN/dxi  (Wriggers 4.45).
		Matrix3d JeRef = Xref.transpose() * dNdxi;
		double detJeRef = JeRef.determinant();
		Matrix3d JeRefInv = JeRef.inverse();

		// Current Jacobian j_e = x_cur^T dN/dxi.
		Matrix3d jeCur = xcur.transpose() * dNdxi;

		// F = j_e * J_e^{-1}  (Wriggers 4.50 / 4.5-4.7).
		Matrix3d F = jeCur * JeRefInv;

		// Material law -> Pk1st -> Kirchhoff  (our S = book's tau).
		Matrix3d Pk1st = material.computeStressPk1st(F, gp.state());
		Matrix3d SKirchhoff = Pk1st * F.transpose();

		// Spatial shape derivatives (8 x 3).
		Matrix3d jeCurInv = jeCur.inverse();
		Eigen::Matrix<double, 8, 3> dNdx = dNdxi * jeCurInv;

		// B0 matrix (Wriggers 4.94 in 3D): rows {11,22,33,12,23,13}, 24 cols.
		Eigen::Matrix<double, 6, 24> B0 = Eigen::Matrix<double, 6, 24>::Zero();
		for (int I = 0; I < 8; ++I) {
			double dN1 = dNdx(I, 0);
			double dN2 = dNdx(I, 1);
			double dN3 = dNdx(I, 2);
			int c0 = 3 * I;
			B0(0, c0 + 0) = dN1;
			B0(1, c0 + 1) = dN2;
			B0(2, c0 + 2) = dN3;
			B0(3, c0 + 0) = dN2;
			B0(3, c0 + 1) = dN1;
			B0(4, c0 + 1) = dN3;
			B0(4, c0 + 2) = dN2;
			B0(5, c0 + 0) = dN3;
			B0(5, c0 + 2) = dN1;
		}

		Eigen::Matrix<double, 6, 1> SVoigt;
		SVoigt(0) = SKirchhoff(0, 0);
		SVoigt(1) = SKirchhoff(1, 1);
		SVoigt(2) = SKirchhoff(2, 2);
		SVoigt(3) = SKirchhoff(0, 1);
		SVoigt(4) = SKirchhoff(1, 2);
		SVoigt(5) = SKirchhoff(0, 2);

		Eigen::Matrix<double, 24, 1> fGp =
			B0.transpose() * SVoigt * (detJeRef * gp.weight());
		for (int i = 0; i < 24; ++i) {
			fIntLocal(i) += fGp(i);
		}
	}
}

void Hex8::computeLumpedMass(
	const VectorXd& X0,
	double density,
	VectorXd& mLocal) const
{
	Eigen::Matrix<double, 8, 3> Xref;
	for (int I = 0; I < 8; ++I) {
		int nId = nodeIds_[I];
		Xref(I, 0) = X0(3 * nId + 0);
		Xref(I, 1) = X0(3 * nId + 1);
		Xref(I, 2) = X0(3 * nId + 2);
	}

	double volume = 0.0;
	for (const auto& gp : gaussPoints_) {
		Matrix3d JeRef = Xref.transpose() * gp.dNdxi();
		volume += std::abs(JeRef.determinant()) * gp.weight();
	}

	double mNode = density * volume / 8.0;

	mLocal.resize(24);
	for (int I = 0; I < 8; ++I) {
		mLocal(3 * I + 0) = mNode;
		mLocal(3 * I + 1) = mNode;
		mLocal(3 * I + 2) = mNode;
	}
}
