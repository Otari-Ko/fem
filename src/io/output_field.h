#pragma once

#include <string>

#include "core/types.h"
#include "element/element.h"

// Abstract cell-centered output field.
//
// A field declares how many components it writes per element (1 for a
// scalar, 3 for a vector, 6 for a symmetric tensor, 9 for a full 3x3
// tensor, etc.) and how to compute those components for a single element
// given the current kinematic context. The VtkWriter collects a list of
// fields from the caller, iterates elements, and emits a <CellData>
// DataArray per field.
//
// Fields are expected to be cheap to evaluate and stateless; any expensive
// pre-work (e.g. assembling F, re-calling the material) should be encoded
// once inside the relevant Element method (see
// Element::computeAverageCauchyStress) and reused by multiple fields.
// The material is reached through the element itself (Element::material()
// or Element::computeAverageCauchyStress) — fields don't need to know
// which model is attached.
//
// Extending: add a new subclass that overrides name(), numComponents() and
// evaluate(). No change to Element, VtkWriter, or existing fields is needed.
class OutputField {
public:
	virtual ~OutputField() = default;

	// Name of the DataArray emitted in the .vtu (shown in ParaView's
	// "Information" panel and used by field selectors).
	virtual std::string name() const = 0;

	// Number of scalar components per element (1 = scalar, 3 = vector,
	// 9 = 3x3 tensor in row-major order, etc.).
	virtual int numComponents() const = 0;

	// Evaluate the field for a single element and write numComponents()
	// doubles into `out`. `X0` and `u` are the mesh-wide reference
	// coordinates and current displacements. The material attached to the
	// element is reached internally via Element::material() / the various
	// computeXxx methods — implementations don't take it explicitly.
	//
	// Element is passed by non-const reference because fields derived from
	// the Cauchy stress drive Element::computeAverageCauchyStress, which
	// probes the material with MaterialState& (mutating history for
	// history-dependent materials). For the hyperelastic materials used in
	// Iter 2 the "mutation" is a no-op; with the MCT adapter (Iter 3+)
	// callers will need a probe-safe path.
	virtual void evaluate(
		Element& e,
		const VectorXd& X0,
		const VectorXd& u,
		double* out) const = 0;
};
