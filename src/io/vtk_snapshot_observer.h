#pragma once

#include <memory>
#include <utility>

#include "io/vtk_writer.h"
#include "solver/step_observer.h"

// StepObserver adapter around VtkWriter.
//
// Owns a VtkWriter instance and emits a .vtu snapshot every
// `everyNSteps` steps (and the initial state at step 0). At finalize()
// time, asks the writer to flush its .pvd collection so ParaView can play
// the series back as an animation.
//
// Use this through ExplicitCDSolver::addObserver. Multiple
// VtkSnapshotObservers can coexist if you want to emit the same series at
// different cadences or into different directories — each holds its own
// writer.
class VtkSnapshotObserver : public StepObserver {
public:
	// `writer` is move-owned by the observer. `everyNSteps` must be > 0;
	// the step-0 initial state is always emitted (independent of stride)
	// so the .pvd has a baseline frame.
	VtkSnapshotObserver(VtkWriter writer, int everyNSteps)
		: writer_(std::move(writer)), everyN_(everyNSteps) {}

	void onStep(int step, double t, const StepContext& ctx) override
	{
		if (step == 0 || (everyN_ > 0 && step % everyN_ == 0)) {
			writer_.writeSnapshot(ctx.mesh, step, t);
		}
	}

	void finalize() override { writer_.finalize(); }

private:
	VtkWriter writer_;
	int everyN_;
};
