#pragma once

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

// Scalar function of time used to scale boundary-condition base values:
//
//     value(t) = baseValue * amplitude(t)
//
// All concrete curves below evaluate to a single double given a single time.
// Curves are owned by the BoundarySpec (or the JSON layer that builds it) and
// referenced by raw pointer from individual BCs — they are immutable once
// constructed and have no per-step state.
class AmplitudeCurve {
public:
	virtual ~AmplitudeCurve() = default;

	// Evaluate the curve at time t.
	virtual double evaluate(double t) const = 0;
};

// Constant value at every t. Used when a BC has no time profile of its own
// but the spec still wants a uniform "no amplitude" placeholder.
class ConstantAmplitude : public AmplitudeCurve {
public:
	explicit ConstantAmplitude(double value);

	double evaluate(double t) const override;

private:
	double value_;
};

// Piecewise-linear ramp:
//   t <= t0       -> v0
//   t0 < t < t1   -> linear interpolation between (t0, v0) and (t1, v1)
//   t >= t1       -> v1
class RampAmplitude : public AmplitudeCurve {
public:
	RampAmplitude(double t0, double t1, double v0, double v1);

	double evaluate(double t) const override;

private:
	double t0_;
	double t1_;
	double v0_;
	double v1_;
};

// Piecewise-linear table of (t_i, v_i) points, sorted ascending in t.
// Outside the range the value is held constant at the first/last entry.
class TableAmplitude : public AmplitudeCurve {
public:
	explicit TableAmplitude(std::vector<std::pair<double, double>> points);

	double evaluate(double t) const override;

private:
	std::vector<std::pair<double, double>> points_;
};

// Unit loading-unloading pulse with zero slope and curvature at all three knots.
class QuinticPulseAmplitude : public AmplitudeCurve {
public:
	QuinticPulseAmplitude(double t0, double tPeak, double t1);

	double evaluate(double t) const override;

private:
	double t0_;
	double tPeak_;
	double t1_;
};

// Sinusoidal: offset + amp * sin(omega * t + phase).
class SineAmplitude : public AmplitudeCurve {
public:
	SineAmplitude(double omega, double phase, double amp, double offset = 0.0);

	double evaluate(double t) const override;

private:
	double omega_;
	double phase_;
	double amp_;
	double offset_;
};

// User-defined amplitude. The formula itself is hand-written in
// UserAmplitude::evaluate (src/bc/amplitude_curve.cpp) and may reference
// any numeric parameters passed in via JSON under the "params" key, e.g.:
//
//   "amplitudes": {
//     "my_law": {
//       "type": "user",
//       "params": { "amp": 1e6, "omega": 6283.0, "ramp": 1e-3 }
//     }
//   }
//
// Parameters are stored verbatim and read inside evaluate via
// params_.at("name"). This lets the formula be tweaked from JSON without
// recompiling. If no parameters are needed, the "params" object may be
// omitted entirely.
class UserAmplitude : public AmplitudeCurve {
public:
	explicit UserAmplitude(std::unordered_map<std::string, double> params);

	double evaluate(double t) const override;

private:
	std::unordered_map<std::string, double> params_;
};
