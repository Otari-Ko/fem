#pragma once

#include <functional>
#include <memory>
#include <vector>

#include "assembler/assembler.h"
#include "bc/pressure_load.h"
#include "core/types.h"
#include "mesh/mesh.h"
#include "solver/step_observer.h"

// Dirichlet boundary conditions for the explicit solver.
//
// A DOF may be either (a) held at zero displacement (listed in `fixedDofs`)
// or (b) driven by a time-dependent prescribed displacement (listed in
// `prescribedDisp`). A DOF that is neither fixed nor prescribed is free.
struct BoundaryConditions {
	// Flat DOF indices (dim * nodeId + comp) held at zero displacement.
	// Their velocity and acceleration are reset to zero every step.
	std::vector<int> fixedDofs;

	// A single prescribed-displacement condition on one DOF.
	struct PrescribedDisp {
		// Flat DOF index.
		int dof;

		// u(t) — called once per step to obtain the current prescribed
		// displacement at this DOF. Velocity is recovered by backward
		// finite difference (u(t) - u(t - dt)) / dt; acceleration is
		// overwritten to zero.
		std::function<double(double)> displacement;
	};

	// List of all prescribed-displacement DOFs.
	std::vector<PrescribedDisp> prescribedDisp;

	// List of compiled pressure loads (one per facet). The assembler
	// iterates through this in its external-force pass each step. See
	// bc/pressure_load.h for the per-entry layout.
	std::vector<PressureLoad> pressureLoads;

	struct PeriodicClass {
		// Global index of the node from which the prescribed jumps are measured.
		int referenceNode;
		// Global indices of the other nodes in the class.
		std::vector<int> dependentNodes;
		// Initial vectors X - Xref, in the same order as dependentNodes.
		std::vector<Vector3d> referenceOffsets;
		// True when the reference node has zero prescribed displacement.
		bool anchored = false;
	};

	std::vector<PeriodicClass> periodicClasses;
	// Prescribed macroscopic deformation gradient at the current time.
	std::function<Matrix3d(double)> FMacro;
};

// Time-stepping parameters for the explicit central-difference solver.
//
// Output cadence is NOT here — it is the concern of individual observers
// (see step_observer.h). Plug a VtkSnapshotObserver / TimeSeriesRecorder
// onto the solver with addObserver() and each holds its own stride.
struct TimeStepping {
	// Fixed time step. The caller must choose it to satisfy the CFL
	// condition (Wriggers 6.17-6.18): dt <= delta * h / c_L, delta in [0.2, 0.9].
	double dt;

	// Requested end time. fixedStepCount(tEnd, dt) determines the full steps.
	double tEnd;

	// Wood velocity corrector, mass-proportional damping [1/time].
	double damping = 0.0;

	// Displacement-increment scheme (Wriggers 6.19) [1/time].
	// At most one of the two damping coefficients may be positive.
	double massDamping = 0.0;
};

// Central-difference explicit integration (Wood's variant — Wriggers
// (6.14)-(6.15), p.210-211):
//
//     u_{n+1} = u_n + dt v_n + 0.5 dt^2 a_n
//     a_{n+1} = M^{-1} (f_ext(t_{n+1}) - f_int(u_{n+1})) - damping v_{n+1}
//     v_{n+1} = v_n + 0.5 dt (a_n + a_{n+1})
//
// The diagonal mass allows the corrector to solve for velocity componentwise.
// With massDamping, the solver instead advances the two most recent corrected
// displacements and reports their backward difference as the velocity.
//
// External force f_ext is assembled by Assembler::assembleExternalForce
// from BoundaryConditions::pressureLoads each step (Iter 3+). It is
// recomputed in the deformed configuration every call, so follower loads
// (Wriggers 4.142, 4.136) are handled automatically.
//
// Assembly is delegated to an Assembler so that different strategies (serial,
// parallel) can be swapped in without touching this class. All output is
// decoupled via the StepObserver extension point (see step_observer.h) — the
// solver has no filesystem or formatting code of its own.
class ExplicitCDSolver {
public:
	// Build the solver and assemble the (constant, reference-config) lumped
	// mass matrix once at construction via the given Assembler.
	ExplicitCDSolver(
		Mesh& mesh,
		Assembler& assembler,
		BoundaryConditions bcs,
		TimeStepping ts);

	// Register an observer. Multiple observers may be attached; each
	// receives onStep() every accepted step, including step 0 (initial
	// state, after the seed acceleration assemble). All observers receive
	// finalize() after run() exits. Ownership is shared so the caller
	// (e.g. fem_run) can still hold the observer for post-run inspection
	// (e.g. read TimeSeriesRecorder samples).
	void addObserver(std::shared_ptr<StepObserver> obs)
	{
		observers_.push_back(std::move(obs));
	}

	// Integrate from t = 0 to t = tEnd. Mutates mesh.u, mesh.v, mesh.a in
	// place. Observers see onStep() at t = 0 and every subsequent step;
	// after the loop, every observer's finalize() is called once.
	void run();

private:
	void integrate();
	// Mesh whose kinematic state is integrated in place.
	Mesh& mesh_;

	// Assembler used every step to compute f_int (and once at construction
	// for the lumped mass).
	Assembler& assembler_;

	// Owned copy of the boundary condition spec.
	BoundaryConditions bcs_;

	// Owned copy of the time-stepping parameters.
	TimeStepping ts_;

	// Diagonal lumped mass (size numDofs). Assembled once at construction.
	VectorXd mDiag_;

	// Attached observers, fired every step.
	std::vector<std::shared_ptr<StepObserver>> observers_;

	// Enforce displacement BCs after the predictor step: zero u at
	// `fixedDofs` and set u = displacement(t) at `prescribedDisp` DOFs.
	void applyDisplacementBCs(double t);

	// Enforce velocity and acceleration BCs after the corrector: zero v and a
	// at fixed DOFs; at prescribed DOFs recover v by backward differencing
	// the current and stored previous displacement, zero a, and advance the
	// stored previous displacement.
	void applyKinematicBCs();

	void updateAccelerations(const VectorXd& fInt, const VectorXd& fExt);
	void applyPeriodicDisplacements(const Matrix3d& FMacro);

	// Previous-step displacement at each prescribed DOF (parallel to
	// bcs_.prescribedDisp). Used for backward-difference velocity recovery.
	std::vector<double> uPrescribedPrev_;
};
