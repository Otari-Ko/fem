#pragma once

#include <array>
#include <memory>

#include "core/types.h"
#include "element/element_base.h"
#include "element/hourglass_ganzenmueller.h"

// 8-node hexahedron, 3D.
//
// Node ordering in parent space (xi, eta, zeta) matches VTK cell type 12
// and Wriggers (4.40):
//   I = 0 : (-1, -1, -1)    I = 4 : (-1, -1, +1)
//   I = 1 : (+1, -1, -1)    I = 5 : (+1, -1, +1)
//   I = 2 : (+1, +1, -1)    I = 6 : (+1, +1, +1)
//   I = 3 : (-1, +1, -1)    I = 7 : (-1, +1, +1)
// Shape functions:
//   N_I = (1/8)(1 + xi_I xi)(1 + eta_I eta)(1 + zeta_I zeta).
//
// Inherits from ElementBase<8, 3>, which owns the shape-typed GaussPoint
// storage and the cached reference-coordinate matrix Xref. Hex8 itself
// only provides the shape functions and the kinematic / constitutive
// pipelines specific to this element family.
class Hex8 : public ElementBase<8, 3> {
public:
	// Build a Hex8 with the given quadrature rule (1-point reduced or
	// 2x2x2 full).
	//
	//   hourglassStiffness — penalty stiffness k_hg (Pa) for Ganzenmueller
	//     hourglass control. Applied only when the quadrature has a single
	//     point (reduced integration). Pass 0.0 to disable stabilization.
	Hex8(const std::array<int, 8>& nodeIds,
		const Quadrature& quadrature,
		double hourglassStiffness = 0.0);

	// Internal force via B_L^T * Pk2nd_voigt (Total Lagrangian, Wriggers 4.97).
	void computeInternalForce(
		const VectorXd& X0,
		const VectorXd& u,
		const MaterialModel& material,
		VectorXd& fIntLocal) override;

	// HRZ lumping — see Element::computeLumpedMass.
	void computeLumpedMass(
		const VectorXd& X0,
		double density,
		VectorXd& mLocal) const override;

	// Volume-weighted mean of the Cauchy stress over this element.
	Matrix3d computeAverageCauchyStress(
		const VectorXd& X0,
		const VectorXd& u,
		const MaterialModel& material) override;

protected:
	// Shape functions and dN/dxi at an arbitrary parent-space point.
	void computeShape(
		const Vector3d& xi,
		NMat& N,
		DnMat& dNdxi) const override;

private:
	// Ganzenmueller-style hourglass stabilizer. Non-null only when the
	// quadrature rule has a single point and hourglassStiffness > 0.
	std::unique_ptr<HourglassGanzenmueller<3, 8>> hourglassStab_;
};
