#pragma once

#include <filesystem>
#include <fstream>
#include <memory>
#include <utility>
#include <vector>

#include "io/time_probe.h"
#include "solver/step_observer.h"

// StepObserver that samples a list of TimeProbes every `everyNSteps`
// steps and emits a CSV with one row per sample. Columns: `step, t,` then
// one column per probe (or per-component when a probe has more than one).
//
// Step 0 (initial state) is always recorded, regardless of stride.
//
// Wire this onto the solver via ExplicitCDSolver::addObserver. The
// recorder owns the probe instances; the caller may keep the
// shared_ptr<TimeSeriesRecorder> around to inspect samples after the run
// (e.g. tests that compare F vs u_y against an analytical curve).
class TimeSeriesRecorder : public StepObserver {
public:
	// `csvPath` directory must exist; the file is opened immediately so
	// header issues surface at construction, not partway through the run.
	TimeSeriesRecorder(std::vector<std::unique_ptr<TimeProbe>> probes,
		std::filesystem::path csvPath, int everyNSteps);

	void onStep(int step, double t, const StepContext& ctx) override;
	void finalize() override;

private:
	std::vector<std::unique_ptr<TimeProbe>> probes_;
	std::filesystem::path csvPath_;
	std::ofstream csv_;
	int everyN_;
	bool headerWritten_ = false;

	void writeHeader();
};
