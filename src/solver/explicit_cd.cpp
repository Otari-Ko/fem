#include "solver/explicit_cd.h"
#include "solver/time_steps.h"

#include <cmath>
#include <stdexcept>

ExplicitCDSolver::ExplicitCDSolver(
	Mesh& mesh,
	Assembler& assembler,
	BoundaryConditions bcs,
	TimeStepping ts)
	: mesh_(mesh),
	  assembler_(assembler),
	  bcs_(std::move(bcs)),
	  ts_(ts)
{
	if (!std::isfinite(ts_.damping) || ts_.damping < 0.0
		|| !std::isfinite(ts_.massDamping) || ts_.massDamping < 0.0) {
		throw std::invalid_argument("Mass damping must be nonnegative and finite");
	}
	if (ts_.damping > 0.0 && ts_.massDamping > 0.0) {
		throw std::invalid_argument("Choose only one of time.damping and time.mass_damping");
	}
	for (const auto& group : bcs_.periodicClasses) {
		if (group.dependentNodes.size() != group.referenceOffsets.size()) {
			throw std::invalid_argument("Periodic class requires one reference offset per dependent node");
		}
	}
	assembler_.assembleLumpedMass(mesh_, mDiag_);
}

void ExplicitCDSolver::applyPeriodicDisplacements(const Matrix3d& FMacro)
{
	VectorXd& displacements = mesh_.u();
	const Matrix3d displacementGradient = FMacro - Matrix3d::Identity();
	const int dim = mesh_.dim();
	for (const auto& group : bcs_.periodicClasses) {
		auto referenceNodeDisplacement = displacements.segment(dim * group.referenceNode, dim);
		if (group.anchored) {
			referenceNodeDisplacement.setZero();
		} else {
			Vector3d weightedCorrection = Vector3d::Zero();
			Vector3d classMass = Vector3d::Zero();
			classMass.head(dim) = mDiag_.segment(dim * group.referenceNode, dim);
			for (std::size_t i = 0; i < group.dependentNodes.size(); ++i) {
				const int dependentNode = group.dependentNodes[i];
				const auto dependentNodeDisplacement = displacements.segment(dim * dependentNode, dim);
				const auto predictedDifference = dependentNodeDisplacement - referenceNodeDisplacement;
				const Vector3d prescribedDifference = displacementGradient * group.referenceOffsets[i];
				const auto mass = mDiag_.segment(dim * dependentNode, dim);
				classMass.head(dim) += mass;
				weightedCorrection.head(dim) += mass.cwiseProduct(
					predictedDifference - prescribedDifference.head(dim));
			}
			// Constraint impulses must sum to zero in each free translation.
			referenceNodeDisplacement += weightedCorrection.head(dim).cwiseQuotient(classMass.head(dim));
		}
		for (std::size_t i = 0; i < group.dependentNodes.size(); ++i) {
			const int dependentNode = group.dependentNodes[i];
			auto dependentNodeDisplacement = displacements.segment(dim * dependentNode, dim);
			const Vector3d prescribedDifference = displacementGradient * group.referenceOffsets[i];
			dependentNodeDisplacement = referenceNodeDisplacement + prescribedDifference.head(dim);
		}
	}
}

void ExplicitCDSolver::updateAccelerations(const VectorXd& fInt, const VectorXd& fExt)
{
	VectorXd& a = mesh_.a();
	for (int64_t dof = 0; dof < a.size(); ++dof) {
		a(dof) = (fExt(dof) - fInt(dof)) / mDiag_(dof);
	}
}

void ExplicitCDSolver::applyDisplacementBCs(double t)
{
	VectorXd& u = mesh_.u();
	for (int dof : bcs_.fixedDofs) {
		u(dof) = 0.0;
	}
	for (const auto& pd : bcs_.prescribedDisp) {
		u(pd.dof) = pd.displacement(t);
	}
}

void ExplicitCDSolver::applyKinematicBCs()
{
	VectorXd& u = mesh_.u();
	VectorXd& v = mesh_.v();
	VectorXd& a = mesh_.a();

	for (int dof : bcs_.fixedDofs) {
		v(dof) = 0.0;
		a(dof) = 0.0;
	}
	for (int64_t i = 0; i < std::ssize(bcs_.prescribedDisp); ++i) {
		int dof = bcs_.prescribedDisp[i].dof;
		double uCur = u(dof);
		v(dof) = (uCur - uPrescribedPrev_[i]) / ts_.dt;
		a(dof) = 0.0;
		uPrescribedPrev_[i] = uCur;
	}
}

void ExplicitCDSolver::run()
{
	try {
		integrate();
	} catch (...) {
		// Flush only previously accepted samples; preserve the stop diagnostic.
		for (auto& obs : observers_) {
			try { obs->finalize(); } catch (...) {}
		}
		throw;
	}
	for (auto& obs : observers_) obs->finalize();
}

void ExplicitCDSolver::integrate()
{
	const int nSteps = fixedStepCount(ts_.tEnd, ts_.dt);
	VectorXd fInt;
	VectorXd fExt;
	VectorXd& u = mesh_.u();
	VectorXd& v = mesh_.v();
	VectorXd& a = mesh_.a();

	const double dt = ts_.dt;
	const bool useDisplacementIncrements = ts_.massDamping > 0.0;
	const double damping = useDisplacementIncrements ? ts_.massDamping : ts_.damping;
	const double halfDampingStep = 0.5 * dt * damping;
	const double dampingFactor = 1.0 + halfDampingStep;
	const double incrementFactor = (1.0 - halfDampingStep) / dampingFactor;
	const double forceFactor = dt * dt / dampingFactor;
	const auto sampleFMacro = [&](double t) {
		const Matrix3d FMacro = bcs_.FMacro(t);
		if (!FMacro.allFinite()) {
			throw std::runtime_error("Periodic BC macroscopic deformation gradient must be finite");
		}
		return FMacro;
	};
	if (bcs_.FMacro) {
		applyPeriodicDisplacements(sampleFMacro(0.0));
	}

	// Consistent initial state: apply displacement BCs at t=0 before seeding
	// the backward-difference history, so v=0 at prescribed DOFs on the first
	// corrector call.
	applyDisplacementBCs(0.0);
	uPrescribedPrev_.resize(bcs_.prescribedDisp.size());
	for (int64_t i = 0; i < std::ssize(bcs_.prescribedDisp); ++i) {
		uPrescribedPrev_[i] = u(bcs_.prescribedDisp[i].dof);
	}

	// Initial acceleration: a_0 = M^{-1} (f_ext(0) - f_int(u_0)) - damping v_0.
	// For u_0 = 0 and a hyperelastic material, f_int(0) = 0; if the load amplitude has
	// nonzero value at t=0 (e.g. a step-input pressure) f_ext(0) drives the
	// initial acceleration directly.
	//
	// dt = 0: this evaluation only seeds a_0 and must not advance material
	// history — the first real step below is the one that moves ivars from
	// t = 0 to t = dt. Passing ts_.dt here would let history-dependent laws
	// live through one extra step at the initial state.
	assembler_.assembleInternalForce(mesh_, 0.0, fInt);
	assembler_.assembleExternalForce(mesh_, 0.0, bcs_.pressureLoads, fExt);
	updateAccelerations(fInt, fExt);
	if (damping != 0.0) {
		a -= damping * v;
	}
	applyKinematicBCs();
	VectorXd previousDisplacements;
	if (useDisplacementIncrements) {
		previousDisplacements = u - dt * v + 0.5 * dt * dt * a;
	}

	// Observer fan-out for the initial state. Built once and reused — fInt /
	// fExt are reused as the carrier vectors each step (their addresses are
	// stable across iterations).
	StepContext ctx{mesh_, fInt, fExt, mDiag_, ts_.dt};
	for (auto& obs : observers_) obs->onStep(0, 0.0, ctx);

	double t = 0.0;
	VectorXd aPrev;

	for (int step = 1; step <= nSteps; ++step) {
		if (useDisplacementIncrements) {
			// Wriggers (6.19), written in terms of displacement increments.
			// Use the last two corrected displacement fields.
			for (int64_t i = 0; i < u.size(); ++i) {
				const double lastIncrement = u(i) - previousDisplacements(i);
				const double forceAcceleration = (fExt(i) - fInt(i)) / mDiag_(i);
				previousDisplacements(i) = u(i);
				u(i) += incrementFactor * lastIncrement + forceFactor * forceAcceleration;
			}
		} else {
			// Predictor (Wriggers 6.14).
			for (int64_t i = 0; i < u.size(); ++i) {
				u(i) += dt * v(i) + 0.5 * dt * dt * a(i);
			}
		}
		applyDisplacementBCs(t + dt);
		if (bcs_.FMacro) {
			applyPeriodicDisplacements(sampleFMacro(t + dt));
		}

		if (!useDisplacementIncrements) {
			aPrev = a;
		}

		// Store b = M^{-1} (f_ext - f_int) in a until damping is applied.
		// Both forces are recomputed on the deformed configuration each step
		// so follower pressure naturally tracks the current outward normal.
		assembler_.assembleInternalForce(mesh_, ts_.dt, fInt);
		assembler_.assembleExternalForce(mesh_, t + dt, bcs_.pressureLoads, fExt);
		updateAccelerations(fInt, fExt);

		if (useDisplacementIncrements) {
			v = (u - previousDisplacements) / dt;
			a -= damping * v;
		} else {
			// Corrector (Wriggers 6.15).
			for (int64_t i = 0; i < v.size(); ++i) {
				v(i) += 0.5 * dt * (aPrev(i) + a(i));
			}
			if (damping != 0.0) {
				for (int64_t i = 0; i < v.size(); ++i) {
					v(i) /= dampingFactor;
					a(i) -= damping * v(i);
				}
			}
		}

		t += dt;
		applyKinematicBCs();

		for (auto& obs : observers_) obs->onStep(step, t, ctx);
	}
}
