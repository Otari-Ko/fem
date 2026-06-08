#pragma once

#include "core/types.h"

// Base class for per-Gauss-point material state (history / internal variables).
//
// Hyperelastic models (Neo-Hookean) have no history and use a trivial
// empty subclass. The infrastructure exists so that future models with
// history (plasticity, damage, viscosity) can carry their data per Gauss point
// without changing the element or solver interfaces.
//
// One instance per Gauss point; owned by the Mesh (via std::unique_ptr).
class MaterialState {
public:
	// Virtual destructor so derived states can be destroyed through the base
	// pointer stored in the mesh.
	virtual ~MaterialState() = default;

	// Cached Cauchy stress T at this Gauss point, written by the element's
	// computeInternalForce in the same iteration that calls the material law
	// (T = (1/J) F Pk2nd F^T, Wriggers 3.83). Read by output fields
	// (CauchyStressField, VonMisesField) and by Element::computeAverageCauchyStress
	// without re-querying the material — eliminates the second-pass material
	// evaluation at snapshot time, and with it the broken probe-style ivars
	// path for history-dependent laws.
	//
	// Lives on the common base, not on per-material derived states, so every
	// GP carries this slot regardless of material kind.
	Matrix3d T_cauchy = Matrix3d::Zero();

	// Cached max accumulated plastic strain (Odquist parameter) at this GP,
	// written by the material at the same iteration that computes Pk2nd.
	// For aggregate materials (MCT adapter wrapping a CRD with per-direction
	// plasticity / AAA submodels) this is the max over all submodels and all
	// directions — a single scalar per GP for VTU visualisation. Hyperelastic
	// materials leave it at 0 (no plastic history). Read by output fields
	// (MaxOdqvistField) without re-querying the material.
	//
	// Same place-on-base reasoning as T_cauchy: every GP carries this slot
	// regardless of material kind, so output fields can read it
	// polymorphically through MaterialState&.
	double odqvist = 0.0;
};
