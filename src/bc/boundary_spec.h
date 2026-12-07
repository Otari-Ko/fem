#pragma once

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "bc/amplitude_curve.h"
#include "core/types.h"

// High-level, mesh-independent description of the boundary conditions for a
// simulation. Lives between the JSON config (which builds it) and the solver-
// level BoundaryConditions (which is produced by compileBoundarySpec()).
//
// Conventions:
//   * value(X, t) = baseValue * coordinateScale(X) * amplitude(t).
//   * Omitting coordinateScale gives a uniform value over the node set.
//   * If a BC has no amplitude name set, amplitude(t) is implicitly 1.0.
//   * Group names are resolved against Mesh::nodeSet() / Mesh::facetSet() at
//     compile time — the spec itself stores names only.
//   * Dirichlet BCs prescribe DISPLACEMENT (Iter 2 design choice; velocity /
//     acceleration BCs are not exposed). A free DOF appears in no Dirichlet
//     entry; a fully-fixed DOF is just a Dirichlet with baseValue = 0 and no
//     amplitude.

// Single Dirichlet condition: pin a subset of components of every node in a
// node set to a prescribed displacement.
struct DirichletBc {
	struct CoordinateScale {
		int axis;
		double origin;
		double length;
	};

	// Name of a NodeSet registered on the Mesh.
	std::string groupName;

	// Per-component flag: fixed[d] = true means component d is prescribed.
	// Indexing is 0=x, 1=y, 2=z. In a 2D mesh fixed[2] must be false.
	std::array<bool, 3> fixed = {false, false, false};

	// Prescribed displacement vector (component d ignored if fixed[d] false).
	Vector3d baseValue = Vector3d::Zero();

	// Amplitude key into BoundarySpec::amplitudes. Empty string means the
	// implicit constant 1.0 amplitude.
	std::string amplitudeName;

	// Optional factor (X0[axis] - origin) / length at each reference node.
	std::optional<CoordinateScale> coordinateScale;
};

// Pressure boundary condition: scalar pressure applied to every facet in a
// facet set. Sign convention: positive value pushes INTO the body
// (compressive). Direction follows the deformed-facet outward normal each
// step (follower load). Iter 3 wires this into the assembler; the data
// structure lives here so the JSON layer is complete.
struct PressureBc {
	std::string groupName;
	double baseValue = 0.0;
	std::string amplitudeName;
};

// Concentrated nodal force applied to every node in a node set.
struct NodalForceBc {
	std::string groupName;
	Vector3d baseValue = Vector3d::Zero();
	std::string amplitudeName;
};

struct PeriodicBc {
	MatrixXd H = Matrix2d::Zero();
	std::string amplitudeName;
	std::optional<double> tolerance;
};

// Container holding all BCs and the amplitude curves they reference.
// Owns the amplitude-curve objects; the BC structs reference them by name
// only, so the spec can be serialized / round-tripped without dangling
// pointers.
struct BoundarySpec {
	std::unordered_map<std::string, std::unique_ptr<AmplitudeCurve>> amplitudes;
	std::vector<DirichletBc> dirichlet;
	std::vector<PressureBc> pressure;
	std::vector<NodalForceBc> nodalForce;
	std::optional<PeriodicBc> periodic;

	// Convenience lookup: returns nullptr if name is empty (caller treats this
	// as the implicit constant-1 amplitude) or throws std::out_of_range if
	// name is non-empty but not registered.
	const AmplitudeCurve* findAmplitude(const std::string& name) const;
};
