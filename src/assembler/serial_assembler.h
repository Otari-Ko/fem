#pragma once

#include <optional>

#include "assembler/assembler.h"

// Single-threaded Assembler: iterates over elements sequentially and
// scatters their contributions into the global vectors.
//
// Default choice in iteration 1. A thread-parallel variant (OpenMP with
// element coloring or atomics) can be added in a later iteration without
// affecting callers.
class SerialAssembler : public Assembler {
public:
	SerialAssembler() = default;
	explicit SerialAssembler(std::optional<double> nodeMass);

	// Serial loop: for each element, compute the local contribution and
	// scatter it into fInt.
	void assembleInternalForce(Mesh& mesh, double dt, VectorXd& fInt) override;

	// Serial loop: for each element, compute the local lumped mass and
	// scatter it into mDiag.
	void assembleLumpedMass(const Mesh& mesh, VectorXd& mDiag) override;

	// Serial loop: for each pressure load, evaluate p(t), call
	// surface.computePressureForce, and scatter the local force into
	// the global fExt by the surface's spaceDim and node ids.
	void assembleExternalForce(
		const Mesh& mesh,
		double t,
		const std::vector<PressureLoad>& loads,
		VectorXd& fExt) override;

private:
	std::optional<double> nodeMass_;
};
