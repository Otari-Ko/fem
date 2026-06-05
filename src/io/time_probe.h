#pragma once

#include <string>
#include <vector>

#include "solver/step_observer.h"

// Abstract scalar (or short-vector) time-series probe.
//
// A TimeProbe extracts a small number of doubles from the per-step state
// every time it is asked. The parallel here is intentional: just as
// OutputField is the unit of cell-data emitted into .vtu snapshots, a
// TimeProbe is the unit of scalar emitted into time-series outputs (CSV,
// pipes, IPC).
//
// A probe is held by a TimeSeriesRecorder (StepObserver) which decides the
// cadence and the sink. Probes themselves are stateless and reentrant.
//
// Extending: subclass, override name() / numComponents() / evaluate().
// Register in src/io/json/config.cpp::buildTimeProbes if you want JSON
// configurability, otherwise hand-wire from your driver.
class TimeProbe {
public:
	virtual ~TimeProbe() = default;

	// Base column header in the output. The recorder appends per-component
	// suffixes (".x", ".y", ".z", or "[0]"..."[N-1]") when numComponents > 1.
	virtual std::string name() const = 0;

	// 1 for a scalar; 2/3 for an in-plane / spatial vector; arbitrary N
	// for a packed quantity (e.g. all 6 Voigt components of a tensor).
	virtual int numComponents() const { return 1; }

	// Write numComponents() doubles into `out`. Must not mutate `ctx`.
	virtual void evaluate(const StepContext& ctx, double* out) const = 0;
};

// Reaction force on a set of DOFs.
//
// Computes the unbalanced nodal force `f_int - f_ext` summed (component-
// wise) over the supplied DOFs. For a Dirichlet-constrained boundary this
// is the reaction force the solver had to apply to make those DOFs follow
// the prescribed motion. For free DOFs it is the residual (should be ~0
// in equilibrium).
//
// `dofs` are global flat DOF indices, normally produced by the BC
// compilation step or by walking a node set in the calling code:
//
//   for (int n : mesh.nodeSet("loaded")) dofs.push_back(dim * n + component);
//
// numComponents() == 1: result is the scalar component-sum.
class ReactionForceProbe : public TimeProbe {
public:
	ReactionForceProbe(std::string columnName, std::vector<int> dofs);

	std::string name() const override { return name_; }
	void evaluate(const StepContext& ctx, double* out) const override;

private:
	std::string name_;
	std::vector<int> dofs_;
};

// Mean displacement of a set of DOFs.
//
// Reads `ctx.mesh.u()` at each DOF in `dofs` and writes the average.
// Use this in tandem with ReactionForceProbe to log a force-displacement
// curve for a Dirichlet-driven boundary.
class DisplacementProbe : public TimeProbe {
public:
	DisplacementProbe(std::string columnName, std::vector<int> dofs);

	std::string name() const override { return name_; }
	void evaluate(const StepContext& ctx, double* out) const override;

private:
	std::string name_;
	std::vector<int> dofs_;
};
