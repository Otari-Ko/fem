#pragma once

#include <optional>

#include "bc/boundary_spec.h"
#include "core/problem_type.h"
#include "mesh/mesh.h"
#include "solver/explicit_cd.h"

// Convert a high-level, mesh-independent BoundarySpec into the flat,
// solver-level BoundaryConditions struct that ExplicitCDSolver consumes.
//
// What this layer resolves:
//   * group name -> list of node DOFs (Mesh::nodeSet);
//   * Dirichlet "fixed[d]=true with baseValue=0 and no amplitude" is emitted
//     into BoundaryConditions::fixedDofs (the cheap branch in the solver);
//   * Dirichlet with baseValue != 0 OR with an amplitude is emitted into
//     BoundaryConditions::prescribedDisp with a captured std::function that
//     evaluates baseValue * amplitude(t) at each step.
//
// What this layer also handles (Iter 3+):
//   * PressureBc — for every entry, look up the named facet set on the
//     Mesh, ask each parent element for a SurfaceElement on the facet's
//     local face (Element::makeSurfaceElement), and emit one
//     BoundaryConditions::PressureLoad per facet, with a closure that
//     evaluates baseValue * amplitude(t).
//
// What this layer does NOT yet handle:
//   * NodalForceBc — external nodal forces are not part of the Iter 2 / 3
//     solver path; PressureBc covers all surface-traction needs for
//     pressure-loaded simulations. If the spec contains nodalForce
//     entries, this function throws std::runtime_error.
//
// The returned BoundaryConditions captures pointers into the spec's amplitude
// curves: callers MUST keep the BoundarySpec alive for at least as long as
// the solver runs. Periodicity requires an explicit PlaneStrain or
// ThreeDimensional problem type.
BoundaryConditions compileBoundarySpec(const BoundarySpec& spec, const Mesh& mesh,
	std::optional<ProblemType> problemType = std::nullopt);
