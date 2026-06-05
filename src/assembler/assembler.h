#pragma once

#include <vector>

#include "bc/pressure_load.h"
#include "core/types.h"

class Mesh;

// Abstract interface for global vector / matrix assembly.
//
// The Assembler is the bridge between per-element computations and global
// vectors/matrices. It owns the scatter/add logic but no data — a single
// Assembler instance can be reused across many meshes.
//
// Rationale for a class (rather than free functions):
//   - Strategies can be swapped (serial, OpenMP, coloring, lock-free).
//   - Iteration 5 adds `assembleTangentStiffness` returning a sparse matrix;
//     keeping all assembly under one interface avoids scattering that logic
//     across the codebase.
//   - Subclasses can cache data across calls (e.g. graph colorings).
//
// Iteration 1 implements only SerialAssembler.
class Assembler {
public:
	// Virtual destructor so concrete assemblers can be owned through the base.
	virtual ~Assembler() = default;

	// Assemble the global internal force vector from all elements' Gauss-point
	// stress evaluations. Mutates per-GP material state in the mesh's
	// elements (history update for models with history).
	//   mesh  — mesh whose elements are evaluated; non-const because element
	//           states may be written.
	//   dt    — current solver time step. Forwarded verbatim to each
	//           Element::computeInternalForce, which forwards it to its
	//           material — used by MCT-style rate-dependent laws to advance
	//           internal variables. Hyperelastic materials ignore it.
	//   fInt  — output, resized to mesh.numDofs() and zeroed before scatter.
	virtual void assembleInternalForce(Mesh& mesh, double dt, VectorXd& fInt) = 0;

	// Assemble the diagonal lumped mass vector. Depends only on reference
	// geometry and density, so the mesh is passed by const reference.
	//   mDiag — output, resized to mesh.numDofs() and zeroed before scatter.
	virtual void assembleLumpedMass(const Mesh& mesh, VectorXd& mDiag) = 0;

	// Assemble the global external-force vector from a list of compiled
	// pressure loads. Each load owns a SurfaceElement that recomputes its
	// outward normal and surface jacobian in the deformed configuration on
	// every call (follower load — Wriggers 4.142 / 4.136).
	//
	//   mesh   — read-only access to X0 + u (the kinematic state needed by
	//            the SurfaceElement).
	//   t      — current simulation time, fed to each load's
	//            pressureAtTime closure.
	//   loads  — compiled pressure loads (typically
	//            BoundaryConditions::pressureLoads). May be empty: the
	//            assembler must still zero fExt to mesh.numDofs().
	//   fExt   — output, resized to mesh.numDofs() and zeroed before scatter.
	virtual void assembleExternalForce(
		const Mesh& mesh,
		double t,
		const std::vector<PressureLoad>& loads,
		VectorXd& fExt) = 0;
};
