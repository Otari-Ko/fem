#pragma once

#include <unordered_map>

#include "io/output_field.h"

class Mesh;

// Element region index, in sorted physical-group-name order for Gmsh meshes.
// Bind once after mesh construction; the mesh must outlive evaluations.
class RegionIdField : public OutputField {
public:
	std::string name() const override { return "region_id"; }
	int numComponents() const override { return 1; }
	void bindMesh(const Mesh& mesh);
	void evaluate(Element& e, const VectorXd& X0, const VectorXd& u, double* out) const override;
private:
	std::unordered_map<const Element*, int> regions_;
};

// Standard cell-centered fields shipped with the solver. Each is computed
// from the volume-weighted Cauchy stress returned by
// Element::computeAverageCauchyStress, so they share the same integration
// rule and weighting conventions as the assembler.

// Cauchy stress in Voigt notation — 6 independent components of the
// symmetric 3x3 tensor, with the three diagonal ("normal") entries first
// since those are usually the ones one looks at in ParaView:
//   {T_11, T_22, T_33, T_12, T_23, T_13}
// Same ordering as the B_L / Pk2nd internals elsewhere in the solver
// (see Wriggers / CLAUDE.md convention). Plane-strain, plane-stress and
// axisymmetric elements fill T_33 with the through-thickness value, so
// 2D and 3D meshes produce the same field layout.
class CauchyStressField : public OutputField {
public:
	std::string name()          const override { return "CauchyStress"; }
	int         numComponents() const override { return 6; }

	void evaluate(
		Element& e,
		const VectorXd& X0,
		const VectorXd& u,
		double* out) const override;
};

// Scalar von Mises equivalent stress:
//   sigma_eq = sqrt(3/2 * s:s),   s = T - (tr T / 3) I
// Scalar summary of the deviatoric magnitude, useful as a quick first look
// at where the structure is loaded.
class VonMisesField : public OutputField {
public:
	std::string name()          const override { return "CauchyMises"; }
	int         numComponents() const override { return 1; }

	void evaluate(
		Element& e,
		const VectorXd& X0,
		const VectorXd& u,
		double* out) const override;
};

// Scalar volume-weighted mean of the Odquist parameter (accumulated plastic
// strain) over an element. Reads the per-Gauss-point cache
// MaterialState::odqvist, populated by MctAdapter::computeStressPk2nd at the
// same iteration that advances the material's plastic state — no material
// call at output time, no perturbation of ivars. For materials with no plastic
// history (hyperelastic) the cache stays at 0.0 and this field reports 0
// everywhere.
//
// Aggregation per element is volume-weighted mean over the owned Gauss points
// (same dV0 weighting as CauchyStressField), via Element::computeAverageOdqvist.
// For 1-pt integration (the project default) this degenerates to the single
// GP's value verbatim.
class MeanOdqvistField : public OutputField {
public:
	std::string name()          const override { return "MeanOdqvist"; }
	int         numComponents() const override { return 1; }

	void evaluate(
		Element& e,
		const VectorXd& X0,
		const VectorXd& u,
		double* out) const override;
};
