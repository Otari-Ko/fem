#include "element/quad4.h"

namespace {

// Parent-coordinate nodal values for the Quad4 node ordering.
constexpr double kXi[4]  = {-1.0, +1.0, +1.0, -1.0};
constexpr double kEta[4] = {-1.0, -1.0, +1.0, +1.0};

} // namespace

Quad4::Quad4(
	const std::array<int, 4>& nodeIds,
	const Quadrature& quadrature)
	: Element(
		/*numNodes=*/4,
		/*dim=*/2,
		std::vector<int>(nodeIds.begin(), nodeIds.end()),
		quadrature)
{
	initializeGaussPointShapeValues();
}

void Quad4::evalShapeFunctions(
	const Vector3d& xi,
	VectorXd& N,
	MatrixXd& dNdxi) const
{
	double x = xi(0);
	double e = xi(1);

	N.resize(4);
	dNdxi.resize(4, 2);
	for (int I = 0; I < 4; ++I) {
		N(I) = 0.25 * (1.0 + kXi[I] * x) * (1.0 + kEta[I] * e);
		dNdxi(I, 0) = 0.25 * kXi[I]  * (1.0 + kEta[I] * e);
		dNdxi(I, 1) = 0.25 * kEta[I] * (1.0 + kXi[I]  * x);
	}
}

void Quad4::computeInternalForce(
	const VectorXd& X0,
	const VectorXd& u,
	const MaterialModel& material,
	VectorXd& fIntLocal)
{
	fIntLocal = VectorXd::Zero(8);

	// Assemble nodal coordinate matrices (4x2): rows are nodes.
	Eigen::Matrix<double, 4, 2> Xref;
	Eigen::Matrix<double, 4, 2> xcur;
	for (int I = 0; I < 4; ++I) {
		int nId = nodeIds_[I];
		Xref(I, 0) = X0(2 * nId + 0);
		Xref(I, 1) = X0(2 * nId + 1);
		xcur(I, 0) = Xref(I, 0) + u(2 * nId + 0);
		xcur(I, 1) = Xref(I, 1) + u(2 * nId + 1);
	}

	for (auto& gp : gaussPoints_) {
		// dN/dxi is cached at each GP (4 x 2).
		const MatrixXd& dNdxi = gp.dNdxi();

		// Reference Jacobian J_e = X_ref^T dN/dxi  (Wriggers 4.35).
		Matrix2d JeRef = Xref.transpose() * dNdxi;
		double detJeRef = JeRef.determinant();
		Matrix2d JeRefInv = JeRef.inverse();

		// Current Jacobian j_e = x_cur^T dN/dxi.
		Matrix2d jeCur = xcur.transpose() * dNdxi;

		// Planar deformation gradient F_2D = j_e * J_e^{-1}
		// (Wriggers 4.50 / 4.5-4.7).
		Matrix2d F2 = jeCur * JeRefInv;

		// Expand to 3x3 with F33 = 1 for plane strain (Wriggers p.131).
		Matrix3d F = Matrix3d::Identity();
		F.block<2, 2>(0, 0) = F2;

		// Material law gives Pk1st; convert to Kirchhoff S = Pk1st F^T
		// (our S = book's tau, Wriggers 3.84).
		Matrix3d Pk1st = material.computeStressPk1st(F, gp.state());
		Matrix3d SKirchhoff = Pk1st * F.transpose();

		// Spatial shape derivatives dN_I/dx = j_e^{-T} dN_I/dxi
		// (row form: dNdx(I, :) = dNdxi(I, :) * j_e^{-1}).
		Matrix2d jeCurInv = jeCur.inverse();
		Eigen::Matrix<double, 4, 2> dNdx = dNdxi * jeCurInv;

		// B0 matrix (Wriggers 4.94), plane strain: rows {11, 22, 12}, 8 cols.
		Eigen::Matrix<double, 3, 8> B0 = Eigen::Matrix<double, 3, 8>::Zero();
		for (int I = 0; I < 4; ++I) {
			double dN1 = dNdx(I, 0);
			double dN2 = dNdx(I, 1);
			B0(0, 2 * I + 0) = dN1;
			B0(1, 2 * I + 1) = dN2;
			B0(2, 2 * I + 0) = dN2;
			B0(2, 2 * I + 1) = dN1;
		}

		// Kirchhoff Voigt (plane strain): in-plane components only.
		Eigen::Vector3d SVoigt;
		SVoigt << SKirchhoff(0, 0), SKirchhoff(1, 1), SKirchhoff(0, 1);

		// Accumulate f_int (Wriggers 4.100). Thickness = 1 for plane strain.
		Eigen::Matrix<double, 8, 1> fGp =
			B0.transpose() * SVoigt * (detJeRef * gp.weight());
		for (int i = 0; i < 8; ++i) {
			fIntLocal(i) += fGp(i);
		}
	}
}

void Quad4::computeLumpedMass(
	const VectorXd& X0,
	double density,
	VectorXd& mLocal) const
{
	// Reference area = sum over Gauss points of det(J_ref) * weight.
	Eigen::Matrix<double, 4, 2> Xref;
	for (int I = 0; I < 4; ++I) {
		int nId = nodeIds_[I];
		Xref(I, 0) = X0(2 * nId + 0);
		Xref(I, 1) = X0(2 * nId + 1);
	}

	double area = 0.0;
	for (const auto& gp : gaussPoints_) {
		Matrix2d JeRef = Xref.transpose() * gp.dNdxi();
		area += std::abs(JeRef.determinant()) * gp.weight();
	}

	// Uniform lumping: rho * A_ref / numNodes (thickness 1).
	double mNode = density * area / 4.0;

	mLocal.resize(8);
	for (int I = 0; I < 4; ++I) {
		mLocal(2 * I + 0) = mNode;
		mLocal(2 * I + 1) = mNode;
	}
}
