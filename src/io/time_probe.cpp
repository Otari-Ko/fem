#include "io/time_probe.h"

#include <cassert>
#include <utility>

#include "mesh/mesh.h"

ReactionForceProbe::ReactionForceProbe(std::string columnName, std::vector<int> dofs)
	: name_(std::move(columnName)), dofs_(std::move(dofs))
{
	assert(!dofs_.empty()
		&& "ReactionForceProbe: empty DOF set has no meaning");
}

void ReactionForceProbe::evaluate(const StepContext& ctx, double* out) const
{
	double sum = 0.0;
	for (int dof : dofs_) {
		sum += ctx.fInt(dof) - ctx.fExt(dof);
	}
	*out = sum;
}

DisplacementProbe::DisplacementProbe(std::string columnName, std::vector<int> dofs)
	: name_(std::move(columnName)), dofs_(std::move(dofs))
{
	assert(!dofs_.empty()
		&& "DisplacementProbe: empty DOF set has no meaning");
}

void DisplacementProbe::evaluate(const StepContext& ctx, double* out) const
{
	const VectorXd& u = ctx.mesh.u();
	double sum = 0.0;
	for (int dof : dofs_) {
		sum += u(dof);
	}
	*out = sum / static_cast<double>(dofs_.size());
}
