#pragma once

#include <array>
#include <memory>

#include "core/problem_type.h"
#include "core/types.h"
#include "element/element_base.h"
#include "element/hourglass_ganzenmueller.h"

// 4-node quadrilateral, plane-strain / plane-stress / axisymmetric.
//
// Node ordering in parent space (xi, eta), counter-clockwise viewed from +z:
//   I = 0 : (-1, -1)
//   I = 1 : (+1, -1)
//   I = 2 : (+1, +1)
//   I = 3 : (-1, +1)
// Shape functions — Wriggers (4.28), p.114:
//   N_I = (1/4)(1 + xi_I xi)(1 + eta_I eta).
//
// Inherits from ElementBase<4, 2>, which owns the shape-typed GaussPoint
// storage and the cached reference-coordinate matrix Xref. Quad4 itself
// only provides the shape functions and the kinematic / constitutive
// pipelines specific to this element family.
class Quad4 : public ElementBase<4, 2> {
public:
	// Build a Quad4 with the given quadrature rule (1-point reduced or 2x2
	// full; the rule is a property of the element, independent of the time
	// integration scheme).
	//
	//   problemType — kinematic assumption that extends the in-plane F_{2x2}
	//     to the 3x3 tensor required by the material. PlaneStrain fixes
	//     F_33 = 1 and off-axis entries to 0; PlaneStress solves sigma_33 = 0
	//     iteratively per Gauss point; Axisymmetric uses the hoop stretch
	//     F_33 = x_1 / X_1. ThreeDimensional is rejected (use Hex8 instead).
	//
	//   hourglassStiffness — penalty stiffness k_hg (Pa) for Ganzenmueller
	//     hourglass control. Applied only when the quadrature has a single
	//     point (reduced integration). Pass 0.0 to disable stabilization.
	//     With multi-point (rank-sufficient) quadrature any positive value
	//     is rejected by assertion, since hourglass modes do not exist there.
	Quad4(const std::array<int, 4>& nodeIds,
		const Quadrature& quadrature,
		ProblemType problemType = ProblemType::PlaneStrain,
		double hourglassStiffness = 0.0);

	// Internal force via B_L^T * Pk2nd_voigt (Total Lagrangian, Wriggers 4.97).
	void computeInternalForce(
		const VectorXd& X0,
		const VectorXd& u,
		const MaterialModel& material,
		VectorXd& fIntLocal) override;

	// HRZ lumping — see Element::computeLumpedMass. For axisymmetric
	// elements the reference volume element is multiplied by 2*pi*X_1 so
	// both m_I and M_e share the same weighting.
	void computeLumpedMass(
		const VectorXd& X0,
		double density,
		VectorXd& mLocal) const override;

	// Volume-weighted mean of the Cauchy stress over this element. See
	// Element for the formula and the probe-mutation caveat.
	Matrix3d computeAverageCauchyStress(
		const VectorXd& X0,
		const VectorXd& u,
		const MaterialModel& material) override;

protected:
	// Shape functions and dN/dxi at an arbitrary parent-space point (used
	// by ElementBase::initializeGaussPointShapeValues at construction).
	void computeShape(
		const Vector3d& xi,
		NMat& N,
		DnMat& dNdxi) const override;

private:
	// Kinematic assumption used to expand F from 2x2 to 3x3. Constant after
	// construction.
	ProblemType problemType_;

	// Ganzenmueller-style hourglass stabilizer. Non-null only when the
	// quadrature rule has a single point and hourglassStiffness > 0.
	std::unique_ptr<HourglassGanzenmueller<2, 4>> hourglassStab_;
};
