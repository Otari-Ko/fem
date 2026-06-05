#include "bc/amplitude_curve.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <utility>

ConstantAmplitude::ConstantAmplitude(double value)
	: value_(value)
{}

double ConstantAmplitude::evaluate(double /*t*/) const
{
	return value_;
}

RampAmplitude::RampAmplitude(double t0, double t1, double v0, double v1)
	: t0_(t0), t1_(t1), v0_(v0), v1_(v1)
{
	assert(t1_ > t0_);
}

double RampAmplitude::evaluate(double t) const
{
	if (t <= t0_) {
		return v0_;
	}
	if (t >= t1_) {
		return v1_;
	}
	const double xi = (t - t0_) / (t1_ - t0_);
	return v0_ + xi * (v1_ - v0_);
}

TableAmplitude::TableAmplitude(std::vector<std::pair<double, double>> points)
	: points_(std::move(points))
{
	assert(!points_.empty());
	for (std::size_t i = 1; i < points_.size(); ++i) {
		assert(points_[i].first > points_[i - 1].first
			&& "TableAmplitude points must be strictly increasing in t");
	}
}

double TableAmplitude::evaluate(double t) const
{
	if (t <= points_.front().first) {
		return points_.front().second;
	}
	if (t >= points_.back().first) {
		return points_.back().second;
	}

	// Binary search for the first point with time > t. Linear interpolation
	// happens between the preceding point and this one.
	auto it = std::upper_bound(points_.begin(), points_.end(), t,
		[](double tQuery, const std::pair<double, double>& p) {
			return tQuery < p.first;
		});

	const auto& hi = *it;
	const auto& lo = *(it - 1);
	const double xi = (t - lo.first) / (hi.first - lo.first);
	return lo.second + xi * (hi.second - lo.second);
}

SineAmplitude::SineAmplitude(double omega, double phase, double amp)
	: omega_(omega), phase_(phase), amp_(amp)
{}

double SineAmplitude::evaluate(double t) const
{
	return amp_ * std::sin(omega_ * t + phase_);
}

UserAmplitude::UserAmplitude(std::unordered_map<std::string, double> params)
	: params_(std::move(params))
{}

double UserAmplitude::evaluate(double t) const
{
	// =====================================================================
	// USER-DEFINED FORMULA — WRITE YOUR p(t) (or any scalar amplitude) HERE.
	//
	// Inputs available to you:
	//   t        — current simulation time [s].
	//   params_  — std::unordered_map<std::string, double>, populated from
	//              the JSON "params" object of this amplitude entry. Read
	//              values via params_.at("name"); throws std::out_of_range
	//              if the JSON did not supply that key.
	//
	// Return: the scalar value of the amplitude at time t. For pressure BCs
	// the final load is baseValue * evaluate(t), so you can either
	//   * keep PressureBc.value = 1.0 in JSON and put the entire physical
	//     pressure formula here, or
	//   * keep PressureBc.value = <peak pressure> and return a dimensionless
	//     shape function (ramp, pulse, etc.).
	//
	// The body below throws so that an unconfigured "user" amplitude can
	// never silently feed zero into the solver. Delete the throw and write
	// your formula.
	// =====================================================================
	(void)t;
	throw std::logic_error(
		"UserAmplitude::evaluate is not implemented — "
		"write your formula in src/bc/amplitude_curve.cpp");
}
