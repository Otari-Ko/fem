#pragma once

#include <Eigen/Dense>

// Ganzenmueller-style hourglass stabilization for under-integrated elements.
//
// Background. Under reduced (1-point) integration, Quad4 and Hex8 have
// zero-energy "hourglass" modes — spurious deformation patterns that produce
// no strain at the single Gauss point and therefore no resisting internal
// force. Without stabilization these modes are free to grow and destroy the
// numerical solution.
//
// Method (Ganzenmueller et al., originally for SPH; here adapted to FEM).
// The deformation gradient F at the element's center of mass is the best
// linear (affine) fit to the current element deformation. If the element
// were moving purely affinely, each node I would sit at the predicted
// position
//
//     x_predicted^I = x_center + F * (X^I - X_center),
//
// where X_center and x_center are the centroids of the nodes in the
// reference and current configurations respectively. The difference
//
//     err^I = x^I - x_predicted^I
//
// captures the non-affine (hourglass-like) component of the deformation.
// A restoring penalty force
//
//     f_hg^I = k_hg * err^I
//
// is added to the element's internal force, which in the solver's equation
// of motion acts as a spring pulling the node back to the affine position.
//
// Properties (by construction).
//   * Pure translation: err = 0 for all nodes. No contribution.
//   * Pure rotation (F = R with R R^T = I): err = 0 for all nodes.
//     The method is objective — frame-indifferent — automatically, because
//     F captures the rigid rotation and the prediction rotates with it.
//   * Uniform stretch (F = diag(lambda)): err = 0 for all nodes.
//   * Any higher-order mode (hourglass, curvature, etc.): err != 0 and the
//     penalty opposes the mode.
//   * sum_I f_hg^I = 0 automatically because sum_I(X^I - X_center) = 0 by
//     definition of the centroid; no spurious net force on the element.
//   * sum_I X^I x f_hg^I = 0 for rigid motion (no spurious net moment).
//
// Stiffness parameter k_hg. Physically this is a spring constant (force per
// unit length). A typical choice:
//     k_hg = alpha * mu  (2D plane strain with unit thickness)
//     k_hg = alpha * mu * L_char  (3D with a characteristic element length)
// with alpha ~ 0.01-0.1. Too small and hourglass still grows; too large and
// the physical response is measurably altered. In this project k_hg is
// supplied by the caller as an explicit construction parameter of the
// stabilized element.
//
// This class is stateless apart from k_hg. One instance per stabilized
// element, constructed with the element.
template<int Dim, int NumNodes>
class HourglassGanzenmueller {
public:
	using NodeMat  = Eigen::Matrix<double, NumNodes, Dim>;
	using DefGrad  = Eigen::Matrix<double, Dim, Dim>;
	using LocalVec = Eigen::Matrix<double, NumNodes * Dim, 1>;

	explicit HourglassGanzenmueller(double k_hg) : k_hg_(k_hg) {}

	// Compute the hourglass force contribution for the given geometry and
	// center-of-element deformation gradient.
	//   Xref — reference nodal coordinates (NumNodes x Dim).
	//   xcur — current  nodal coordinates (NumNodes x Dim).
	//   F    — deformation gradient at the element center (Dim x Dim).
	// Returns f_hg^{Ii} = k_hg * (xcur^I_i - (xcen_i + F_{ij} (X^I_j - Xcen_j)))
	// packed in flat node-DOF order: (node0_x, node0_y, [node0_z,] node1_x, ...).
	LocalVec computeContribution(
		const NodeMat& Xref,
		const NodeMat& xcur,
		const DefGrad& F) const
	{
		LocalVec fHg = LocalVec::Zero();

		// Reference and current centroids (row vectors of column means).
		Eigen::Matrix<double, 1, Dim> Xcen = Xref.colwise().mean();
		Eigen::Matrix<double, 1, Dim> xcen = xcur.colwise().mean();

		for (int I = 0; I < NumNodes; ++I) {
			// Node position relative to the reference centroid (row, 1 x Dim).
			Eigen::Matrix<double, 1, Dim> dX = Xref.row(I) - Xcen;

			// Predicted current position under pure affine motion:
			//   x_pred = xcen + dX * F^T    (row-vector form).
			Eigen::Matrix<double, 1, Dim> x_pred = xcen + dX * F.transpose();

			// Non-affine error at this node.
			Eigen::Matrix<double, 1, Dim> err = xcur.row(I) - x_pred;

			for (int d = 0; d < Dim; ++d) {
				fHg(Dim * I + d) = k_hg_ * err(d);
			}
		}
		return fHg;
	}

	// Stabilization stiffness in whatever units the element chose.
	double stiffness() const { return k_hg_; }

private:
	double k_hg_;
};
