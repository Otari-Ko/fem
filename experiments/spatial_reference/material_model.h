#pragma once

#include <memory>

#include "core/types.h"
#include "material/material_state.h"

// Abstract material interface used by the explicit solver.
// Only stress computation is required — no consistent tangent (CTO) in
// iteration 1, since explicit central-difference integration does not need it.
//
// Naming follows the project convention:
//   Pk2nd = 2nd Piola-Kirchhoff  (Wriggers "S")
//   Pk1st = 1st Piola-Kirchhoff  (Wriggers "P")
//   S     = Kirchhoff stress      (Wriggers "tau")
//   T     = Cauchy stress         (Wriggers "sigma")
class MaterialModel {
public:
	// Virtual destructor so concrete models can be owned through this base.
	virtual ~MaterialModel() = default;

	// Compute the 1st Piola-Kirchhoff stress at the given deformation gradient.
	//
	//   F      — 3x3 deformation gradient (caller extends 2D cases to 3x3).
	//   state  — per-Gauss-point history; hyperelastic models ignore it,
	//            history-dependent models may read and update it.
	// Returns Pk1st = F * Pk2nd — Wriggers (3.83). The full 3x3 tensor is
	// returned regardless of problem dimension; the caller extracts the
	// relevant Voigt components.
	virtual Matrix3d computeStressPk1st(
		const Matrix3d& F,
		MaterialState& state) const = 0;

	// Factory for a fresh history state attached to a new Gauss point.
	// Returns the model-appropriate MaterialState subclass.
	virtual std::unique_ptr<MaterialState> createState() const = 0;

	// Reference mass density rho_0 (kg/m^3 in SI). Used by the mesh to build
	// the lumped mass matrix.
	virtual double density() const = 0;

	// Dilatational (longitudinal) wave speed c_L, used by the caller to pick a
	// CFL-safe time step — Wriggers (6.17)-(6.18).
	virtual double waveSpeed() const = 0;
};
