#pragma once

#include <functional>
#include <memory>

#include "surface/surface_element.h"

// One compiled pressure-load entry — a SurfaceElement attached to a single
// facet of a volume element, paired with a closure that evaluates the
// time-varying scalar pressure (positive = INTO the body).
//
// Lives in its own header to break the dependency cycle between
// assembler/assembler.h (needs to consume a list of loads) and
// solver/explicit_cd.h (defines BoundaryConditions, which carries them).
//
// Lifecycle:
//   * Built by compileBoundarySpec from a BoundarySpec::PressureBc plus the
//     facet set named by that BC. One PressureLoad per facet — i.e. per
//     (volume element, local face) pair. The volume element's
//     makeSurfaceElement fabric supplies the SurfaceElement with the right
//     outward-CCW node ordering.
//   * Owned by BoundaryConditions; consumed by the Assembler each step.
//   * `surface` is a std::unique_ptr because SurfaceElement is polymorphic
//     (Line2Surface for 2D meshes, Quad4Surface for 3D meshes; future:
//     axisymmetric variant). Move-only — BoundaryConditions becomes
//     move-only as a result, which matches its already-existing usage
//     (compileBoundarySpec returns by value, solver moves it in).
struct PressureLoad {
	// Polymorphic surface element. Owns the global node ids of its facet
	// and the parametric quadrature rule passed at construction.
	std::unique_ptr<SurfaceElement> surface;

	// t -> p(t). Captures both the BC's base value and the amplitude curve
	// pointer. Returning 0 at every t means the load is silently inactive
	// — no special-case branch in the assembler.
	std::function<double(double)> pressureAtTime;
};
