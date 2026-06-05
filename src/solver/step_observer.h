#pragma once

#include <functional>

#include "core/types.h"
#include "mesh/mesh.h"

// Per-step state visible to observers. Captures everything the solver
// already computed for the time step that just finished, so observers do
// not have to re-assemble anything.
//
// `mesh` is non-const because some observers (VTK output, field probes)
// call Element::computeAverageCauchyStress which is non-const due to
// material-scratchpad mutation. Observers that need to mutate u/v/a
// directly should think twice — that breaks the kinematic invariants the
// solver maintains; well-behaved observers are read-only.
struct StepContext {
	Mesh& mesh;
	const VectorXd& fInt;
	const VectorXd& fExt;
	const VectorXd& mDiag;
	double dt;
};

// Extension point fired by ExplicitCDSolver once per accepted step.
//
// Concrete observers:
//   - VtkSnapshotObserver — writes .vtu/.pvd at its own stride;
//   - TimeSeriesRecorder — samples user-supplied probes into a CSV;
//   - any user-supplied observer can ship samples to an external module
//     (ZeroMQ, pipe, embedded Python, ...) by overriding onStep.
//
// Observers are responsible for their own cadence: onStep is invoked every
// step, including step 0 (initial state, after the initial-acceleration
// assemble). An observer that wants strided output keeps a counter or
// modular check internally.
class StepObserver {
public:
	virtual ~StepObserver() = default;

	// Called once per accepted step, right after the solver has assembled
	// fInt and fExt and computed the new acceleration. `step` is 0 for
	// the initial state and increments by one per integration step.
	virtual void onStep(int step, double t, const StepContext& ctx) = 0;

	// Called once after run() exits. Use to flush buffered output (close
	// files, write trailing index, send a "done" signal to an external
	// module, ...). Default is a no-op.
	virtual void finalize() {}
};

// Convenience adapter: build a StepObserver from a free function or lambda
// without having to declare a class for every one-off per-step task. Useful
// for tests that want a quick sampling loop or for hand-wired debugging.
//
// The wrapped function is invoked unconditionally every step. If only some
// steps matter, the lambda body should check `step` itself.
class LambdaObserver : public StepObserver {
public:
	using Fn = std::function<void(int step, double t, const StepContext& ctx)>;

	explicit LambdaObserver(Fn fn) : fn_(std::move(fn)) {}

	void onStep(int step, double t, const StepContext& ctx) override
	{
		fn_(step, t, ctx);
	}

private:
	Fn fn_;
};
