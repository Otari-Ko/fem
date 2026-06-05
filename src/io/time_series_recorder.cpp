#include "io/time_series_recorder.h"

#include <cassert>
#include <ios>
#include <limits>
#include <stdexcept>

TimeSeriesRecorder::TimeSeriesRecorder(
	std::vector<std::unique_ptr<TimeProbe>> probes,
	std::filesystem::path csvPath,
	int everyNSteps)
	: probes_(std::move(probes)),
	  csvPath_(std::move(csvPath)),
	  csv_(csvPath_),
	  everyN_(everyNSteps)
{
	if (!csv_) {
		throw std::runtime_error(
			"TimeSeriesRecorder: cannot open '" + csvPath_.string() + "'");
	}
	assert(everyN_ > 0
		&& "TimeSeriesRecorder: everyNSteps must be > 0");

	// Round-trip-safe formatting: max_digits10 (17 for double) guarantees
	// that any double we write can be parsed back to the bit-identical
	// value. Default ostream precision is 6, which silently loses ~1e-8
	// relative — that bites force-displacement curves where the reaction
	// is the small difference of two larger quantities.
	csv_ << std::scientific;
	csv_.precision(std::numeric_limits<double>::max_digits10);
}

void TimeSeriesRecorder::writeHeader()
{
	csv_ << "step,t";
	for (const auto& p : probes_) {
		const std::string base = p->name();
		const int n = p->numComponents();
		if (n == 1) {
			csv_ << ',' << base;
		} else {
			for (int k = 0; k < n; ++k) csv_ << ',' << base << '[' << k << ']';
		}
	}
	csv_ << '\n';
	headerWritten_ = true;
}

void TimeSeriesRecorder::onStep(int step, double t, const StepContext& ctx)
{
	if (!headerWritten_) writeHeader();

	if (step != 0 && step % everyN_ != 0) return;

	csv_ << step << ',' << t;
	for (const auto& p : probes_) {
		const int n = p->numComponents();
		// Small fixed-size buffer is enough — probes return a handful of
		// doubles each; bumping to 32 if you ever pack a full 3x3 tensor.
		double buf[8];
		assert(n <= static_cast<int>(sizeof(buf) / sizeof(buf[0]))
			&& "TimeSeriesRecorder: probe numComponents exceeds local buffer "
			   "(bump the buf[] size if this ever fires)");
		p->evaluate(ctx, buf);
		for (int k = 0; k < n; ++k) csv_ << ',' << buf[k];
	}
	csv_ << '\n';
}

void TimeSeriesRecorder::finalize()
{
	csv_.flush();
	csv_.close();
}
