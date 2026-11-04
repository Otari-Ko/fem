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
//
// Elements integrate the internal force in pure Total Lagrangian form using
// Pk2nd and the B_L matrix (see docs/iteration1_architecture.md). Materials
// therefore return Pk2nd directly; no push-forward happens inside the element.
//
// **Density is NOT part of this interface.** rho is a kinematic property of
// the body (used only by the lumped mass assembly), not a constitutive law.
// It is stored once on the Mesh and threaded into Element::computeLumpedMass
// as an explicit parameter, which keeps MaterialModel focused on the F → S
// mapping and lets a single material instance be reused across bodies with
// different densities.
class MaterialModel {
public:
	// Virtual destructor so concrete models can be owned through this base.
	virtual ~MaterialModel() = default;

	// Compute the 2nd Piola-Kirchhoff stress at the given deformation gradient.
	//
	//   F      — 3x3 deformation gradient (caller extends 2D cases to 3x3).
	//   state  — per-Gauss-point history; hyperelastic models ignore it,
	//            history-dependent models may read and update it.
	//   dt     — time step. Hyperelastic models ignore it. History-dependent
	//            models (viscoelasticity, plasticity, damage; MCT adapter)
	//            use it to advance internal variables. Pass 0.0 for off-line
	//            probes (PlaneStress Newton iteration, output snapshots,
	//            test fixtures) — a zero step is interpreted by rate-dependent
	//            laws as "no advance". The explicit solver itself passes 0.0
	//            once, for the initial-acceleration evaluation before step 1;
	//            implementations must not divide by dt in that case.
	// Returns the symmetric 3x3 Pk2nd tensor — Wriggers (3.104). The caller
	// extracts the appropriate Voigt components (in-plane for 2D, full 6 for 3D).
	//
	// NOT const: the MCT adapter mutates its embedded FeaModelWrapper on every
	// call (the wrapper holds per-model ivars in non-const members). Built-in
	// hyperelastic materials remain effectively pure but conform to the same
	// signature for uniform dispatch.
	virtual Matrix3d computeStressPk2nd(
		const Matrix3d& F,
		MaterialState& state,
		double dt) = 0;

	// Probe-mode Pk2nd evaluation — read-only with respect to per-Gauss-point
	// history. Returns the stress that the material would report at the given
	// deformation gradient F if the per-GP ivars in `state` were the current
	// state. Critically, `state` is taken by `const&` and the method
	// guarantees not to mutate it: rate-dependent, damage, and plasticity
	// laws DO NOT advance their history during a probe. Use this for:
	//
	//   * Snapshot stress fields written to .vtu (CauchyStressField, etc.).
	//   * Sub-iterations inside an element kinematic loop that need the
	//     stress at trial F but must not commit the step (plane-stress F33
	//     Newton, line search, mixed formulations).
	//
	// For purely hyperelastic materials (NeoHookean, StVK) this is identical
	// to computeStressPk2nd(F, state, dt) — there is no history to skip.
	// The two methods are kept distinct so call sites declare their intent at
	// the type level: a probe call CAN'T accidentally advance history.
	//
	// NOT const on the material itself: for the MCT adapter the embedded
	// FeaModelWrapper still mutates its sub-models' scratchpad memory via
	// setIntVariables(...). The "probe" guarantee is about `state`, not
	// about the material object. Thread-safety is unchanged from
	// computeStressPk2nd — one wrapper per (material, thread).
	virtual Matrix3d computeStressPk2ndProbe(
		const Matrix3d& F,
		const MaterialState& state) = 0;

	// Factory for a fresh history state attached to a new Gauss point.
	// Returns the model-appropriate MaterialState subclass.
	virtual std::unique_ptr<MaterialState> createState() const = 0;
};
