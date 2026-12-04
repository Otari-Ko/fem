#pragma once

#include <optional>
#include <vector>

#include "assembler/serial_assembler.h"
#include "core/problem_type.h"
#include "mesh/mesh.h"

class CrystalPlasticityState;

// Optional engineering checks for explicit runs. Length and time use case units.
struct StabilityOptions {
	bool enabled = false;
	bool courant = true;
	bool relaxation = true;
	bool hourglass = true;
	bool quasistatic = true;
	bool smoothStart = true;
	double hourglassLimit = 0.1; // maximum non-affine nodal displacement / h
	std::optional<double> riseTime;
	std::optional<double> travelLength;
	std::optional<double> externalModulus;
};

// Used only for monitored solves or element-wise mass fitting. Each entry
// stores reference data for the actual element and its bound material.
class StabilityAssembler final : public SerialAssembler {
public:
	StabilityAssembler(Mesh& mesh, const StabilityOptions& options, double dt,
	                   bool fitMass, std::optional<double> nodeMass, ProblemType problem);
	~StabilityAssembler() override;
	StabilityAssembler(const StabilityAssembler&) = delete;
	StabilityAssembler& operator=(const StabilityAssembler&) = delete;
	void assembleLumpedMass(const Mesh&, VectorXd& mass) override { mass = masses_; }
	void assembleInternalForce(Mesh& mesh, double stepDt, VectorXd& force) override;
	const VectorXd& masses() const { return masses_; }
	void checkLoadingTime(double riseTime) const;
private:
	struct Cell {
		MatrixXd reference;
		std::vector<MatrixXd> gradients;
		std::vector<VectorXd> shapes;
		double h = 0, speed = 0, slowSpeed = 0;
	};
	const StabilityOptions options_;
	double dt_, travelLength_;
	int step_ = -1;
	bool axisymmetric_;
	std::vector<Cell> cells_;
	VectorXd masses_;
	struct CheckedPoint {
		CrystalPlasticityState* state;
		int previous, index;
	};
	std::vector<CheckedPoint> monitoredPoints_;
};
