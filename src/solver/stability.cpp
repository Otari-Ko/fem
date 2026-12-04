#include "solver/stability.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "material/crystal_plasticity.h"
#include "material/neo_hookean.h"

namespace {
// Bounds on longitudinal stiffness in the reference configuration.
std::pair<double, double> waveModuli(const MaterialModel& material, std::optional<double> external)
{
	if (auto cp = dynamic_cast<const CrystalPlasticity*>(&material)) {
		const auto& p = cp->parameters();
		const double bulk = (p.c11 + 2 * p.c12) / 3;
		const double shear = (p.c11 - p.c12) / 2;
		return {bulk + 4.0/3 * std::min(shear, p.c44), bulk + 4.0/3 * std::max(shear, p.c44)};
	}
	if (auto neo = dynamic_cast<const NeoHookean*>(&material)) {
		const double modulus = neo->k() + 4.0/3 * neo->mu();
		return {modulus, modulus};
	}
	if (external) return {*external, *external};
	throw std::invalid_argument("STABILITY: external material requires stability.external_wave_modulus for wave or mass estimates");
}

void stop(const std::string& reason, int step, double dt, int element, int gp)
{
	const auto location = gp >= 0 ? std::format(" gp={}", gp) : std::string{};
	throw std::runtime_error(std::format("STABILITY STOP step={} t={:.9g} element={}{} {}",
		step, step * dt, element, location, reason));
}

// At a simplex this measure is the inradius. Take the minimum over integration points.
double length(const MatrixXd& gradients) { return 1.0 / gradients.rowwise().norm().sum(); }
}

StabilityAssembler::StabilityAssembler(Mesh& mesh, const StabilityOptions& options, double dt,
	bool fitMass, std::optional<double> nodeMass, ProblemType problem)
	: SerialAssembler(nodeMass), options_(options), dt_(dt),
	  travelLength_(0.0), axisymmetric_(problem == ProblemType::Axisymmetric)
{
	const int dim = mesh.dim();
	const bool waves = fitMass || (options.enabled && (options.courant || options.quasistatic));
	const Eigen::Map<const MatrixXd> X(mesh.X0().data(), dim, mesh.numNodes());
	travelLength_ = options.travelLength.value_or((X.rowwise().maxCoeff() - X.rowwise().minCoeff()).norm());
	VectorXd unitMass = VectorXd::Zero(mesh.numNodes());
	std::vector<double> volumes;
	masses_.setZero(mesh.numDofs());
	if (!fitMass) SerialAssembler::assembleLumpedMass(mesh, masses_);
	for (const auto& ptr : mesh.elements()) {
		auto& element = *ptr;
		auto& c = cells_.emplace_back();
		c.reference.resize(element.numNodes(), dim);
		for (int i = 0; i < element.numNodes(); ++i)
			c.reference.row(i) = X.col(element.nodeIds()[i]).transpose();
		c.h = std::numeric_limits<double>::infinity();
		for (int g = 0; g < element.numGaussPoints(); ++g) {
			auto& grad = c.gradients.emplace_back(element.referenceGradients(g));
			c.h = std::min(c.h, length(grad));
			if (axisymmetric_) c.shapes.push_back(element.shapeValues(g));
		}
		if (!(c.h > 0) || !std::isfinite(c.h)) throw std::domain_error("STABILITY: invalid reference element length");
		if (!waves) continue;
		VectorXd local;
		element.computeLumpedMass(mesh.X0(), 1.0, local);
		double volume = 0;
		for (int i = 0; i < element.numNodes(); ++i) {
			volume += local[i * dim];
			unitMass[element.nodeIds()[i]] += local[i * dim];
		}
		if (!std::isfinite(volume) || !(volume > 0)) throw std::domain_error("STABILITY: invalid reference volume");
		volumes.push_back(volume);
	}
	for (int e = 0; waves && e < mesh.numElements(); ++e) {
		const auto& element = *mesh.elements()[e];
		auto& c = cells_[e];
		const auto [low, high] = waveModuli(element.material(), options.externalModulus);
		double rho = mesh.density().value_or(0.0);
		double slowRho = rho;
		if (fitMass) {
			rho = high * std::pow(dt / c.h, 2);
			slowRho = rho;
			const double share = rho * volumes[e] / element.numNodes();
			for (int n : element.nodeIds()) masses_.segment(n * dim, dim).array() += share;
		} else if (nodeMass) {
			// Conservative element bounds from nodal mass / tributary volume.
			rho = std::numeric_limits<double>::infinity();
			slowRho = 0.0;
			for (int n : element.nodeIds()) {
				const double effective = *nodeMass / unitMass[n];
				rho = std::min(rho, effective);
				slowRho = std::max(slowRho, effective);
			}
		}
		c.speed = std::sqrt(high / rho);
		c.slowSpeed = std::sqrt(low / slowRho);
		if (!(c.slowSpeed > 0) || !(c.speed > 0) || !std::isfinite(c.speed) || !std::isfinite(c.slowSpeed))
			throw std::domain_error(std::format("STABILITY: invalid wave speed element={}", e));
		if (options.enabled && options.courant && dt > (c.h / c.speed) * (1 + 1e-12))
			stop(std::format("COURANT dt={} limit={} h={} c={}", dt, c.h / c.speed, c.h, c.speed), 0, dt, e, 0);
	}
	if (!masses_.allFinite() || masses_.minCoeff() <= 0) throw std::domain_error("STABILITY: invalid nodal mass");
	if (fitMass)
		std::cout << std::format("[fem_run] mass_from_dt: total={} min_node={} max_node={}\n",
			masses_.sum()/dim, masses_.minCoeff(), masses_.maxCoeff());
	// Register all points before changing any flags, also if construction fails.
	if (options.enabled && options.relaxation) {
		for (const auto& element : mesh.elements()) {
			for (int g = 0; g < element->numGaussPoints(); ++g) {
				if (auto* state = dynamic_cast<CrystalPlasticityState*>(&element->gaussPointState(g))) {
					monitoredPoints_.push_back({state, state->relaxationPoint, g});
				}
			}
		}
		for (const auto& p : monitoredPoints_) p.state->relaxationPoint = p.index;
	}
}

StabilityAssembler::~StabilityAssembler()
{
	for (const auto& p : monitoredPoints_) p.state->relaxationPoint = p.previous;
}

void StabilityAssembler::checkLoadingTime(double riseTime) const
{
	const auto it = std::min_element(cells_.begin(), cells_.end(),
		[](const Cell& a, const Cell& b) { return a.slowSpeed < b.slowSpeed; });
	const double passes = riseTime * it->slowSpeed / travelLength_;
	const auto info = std::format("QUASISTATIC passages={:.9g} rise_time={} length={} c={}",
		passes, riseTime, travelLength_, it->slowSpeed);
	if (passes < 10) stop(info, 0, dt_, int(it - cells_.begin()), 0);
	std::cout << "[fem_run] " << (passes < 30 ? "STABILITY WARNING " : "STABILITY ") << info << '\n';
}

void StabilityAssembler::assembleInternalForce(Mesh& mesh, double stepDt, VectorXd& force)
{
	if (!options_.enabled) {
		SerialAssembler::assembleInternalForce(mesh, stepDt, force);
		return;
	}
	++step_;
	const int d = mesh.dim();
	force.setZero(mesh.numDofs());
	MatrixXd u;
	VectorXd local;
	for (int e = 0; e < mesh.numElements(); ++e) {
		auto& element = *mesh.elements()[e];
		const auto& ids = element.nodeIds();
		const auto& c = cells_[e];
		u.resize(element.numNodes(), d);
		for (int i = 0; i < element.numNodes(); ++i) u.row(i) = mesh.u().segment(ids[i]*d, d).transpose();
		for (int g = 0; g < element.numGaussPoints(); ++g) {
			const auto& grad = c.gradients[g];
			const MatrixXd F = MatrixXd::Identity(d,d) + u.transpose() * grad;
			const double hoop = axisymmetric_ ? 1 + c.shapes[g].dot(u.col(0)) / c.shapes[g].dot(c.reference.col(0)) : 1;
			const double J = F.determinant() * hoop;
			if (!std::isfinite(J) || !(J > 0) || !(hoop > 0))
				stop(std::format("GEOMETRY detF={} hoop={}", J, hoop), step_, dt_, e, g);
			if (options_.courant && step_ > 0) {
				// Transit estimate on the current cell, with rho=rho0/J and reference moduli.
				const double limit = length(grad * F.inverse()) / (c.speed * std::sqrt(J));
				if (!std::isfinite(limit) || dt_ > limit * (1 + 1e-12))
					stop(std::format("COURANT dt={} limit={}", dt_, limit), step_, dt_, e, g);
			}
			if (options_.hourglass && element.numGaussPoints() == 1 && element.numNodes() > d+1) {
				const MatrixXd nonaffine = (u.rowwise() - u.colwise().mean())
					- (c.reference.rowwise() - c.reference.colwise().mean()) * (u.transpose()*grad).transpose();
				const double amplitude = nonaffine.rowwise().norm().maxCoeff() / c.h;
				if (!(amplitude <= options_.hourglassLimit))
					stop(std::format("HOURGLASS nonaffine/h={} limit={}", amplitude, options_.hourglassLimit), step_, dt_, e, g);
			}
		}
		try {
			element.computeInternalForce(mesh.X0(), mesh.u(), stepDt, local);
		} catch (const std::exception& error) {
			stop(error.what(), step_, dt_, e, -1);
		}
		if (!local.allFinite()) stop("NONFINITE internal force", step_, dt_, e, -1);
		for (int g = 0; g < element.numGaussPoints(); ++g) {
			const auto& state = element.gaussPointState(g);
			if (!state.T_cauchy.allFinite() || !std::isfinite(state.odqvist))
				stop("NONFINITE material state", step_, dt_, e, g);
		}
		for (int i = 0; i < element.numNodes(); ++i)
			force.segment(ids[i]*d,d) += local.segment(i*d,d);
	}
}
