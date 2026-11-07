#include "solver/explicit_cd.h"

#include <cmath>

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
	assembler_.assembleLumpedMass(mesh_, mDiag_);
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
	VectorXd fInt;
	VectorXd fExt;
	VectorXd& u = mesh_.u();
	VectorXd& v = mesh_.v();
	VectorXd& a = mesh_.a();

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
	for (int64_t i = 0; i < a.size(); ++i) {
		a(i) = (fExt(i) - fInt(i)) / mDiag_(i);
	}
	const double damping = ts_.damping;
	if (damping != 0.0) {
		a -= damping * v;
	}
	applyKinematicBCs();

	// Observer fan-out for the initial state. Built once and reused — fInt /
	// fExt are reused as the carrier vectors each step (their addresses are
	// stable across iterations).
	StepContext ctx{mesh_, fInt, fExt, mDiag_, ts_.dt};
	for (auto& obs : observers_) obs->onStep(0, 0.0, ctx);

	double t = 0.0;
	const int nSteps = static_cast<int>(std::ceil(ts_.tEnd / ts_.dt));
	const double dampingFactor = 1.0 + 0.5 * ts_.dt * damping;

	for (int step = 1; step <= nSteps; ++step) {
		double dt = ts_.dt;

		// Predictor: u_{n+1} = u_n + dt v_n + 0.5 dt^2 a_n  (Wriggers 6.14).
		for (int64_t i = 0; i < u.size(); ++i) {
			u(i) += dt * v(i) + 0.5 * dt * dt * a(i);
		}
		applyDisplacementBCs(t + dt);

		VectorXd aPrev = a;

		// Store b = M^{-1} (f_ext - f_int) in a until damping is applied.
		// Both forces are recomputed on the deformed configuration each step
		// so follower pressure naturally tracks the current outward normal.
		assembler_.assembleInternalForce(mesh_, ts_.dt, fInt);
		assembler_.assembleExternalForce(mesh_, t + dt, bcs_.pressureLoads, fExt);
		for (int64_t i = 0; i < a.size(); ++i) {
			a(i) = (fExt(i) - fInt(i)) / mDiag_(i);
		}

		// Wood corrector numerator (Wriggers 6.15 with a_{n+1} = b - damping v_{n+1}).
		for (int64_t i = 0; i < v.size(); ++i) {
			v(i) += 0.5 * dt * (aPrev(i) + a(i));
		}
		if (damping != 0.0) {
			for (int64_t i = 0; i < v.size(); ++i) {
				v(i) /= dampingFactor;
				a(i) -= damping * v(i);
			}
		}

		t += dt;
		applyKinematicBCs();

		for (auto& obs : observers_) obs->onStep(step, t, ctx);
	}

	for (auto& obs : observers_) obs->finalize();
}
