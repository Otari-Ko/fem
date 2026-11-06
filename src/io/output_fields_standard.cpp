#include "io/output_fields_standard.h"

#include <cmath>

#include "mesh/mesh.h"

void RegionIdField::bindMesh(const Mesh& mesh)
{
	regions_.clear();
	regions_.reserve(mesh.elements().size());
	for (int e = 0; e < mesh.numElements(); ++e)
		regions_.emplace(mesh.elements()[e].get(), mesh.elementRegion(e));
}

void RegionIdField::evaluate(
	Element& e, const VectorXd& /*X0*/, const VectorXd& /*u*/, double* out) const
{
	out[0] = regions_.at(&e);
}

void CauchyStressField::evaluate(
	Element& e,
	const VectorXd& X0,
	const VectorXd& u,
	double* out) const
{
	// computeAverageCauchyStress reads the per-GP Cauchy cache populated
	// during the step's internal-force pass — no material call at output
	// time, so history-dependent ivars are never touched on this path.
	Matrix3d T = e.computeAverageCauchyStress(X0, u);
	// Voigt ordering {11, 22, 33, 12, 23, 13}: diagonals first, then
	// off-diagonals in ascending (i, j) pairs. Matches the convention the
	// rest of the solver (Pk2nd Voigt, B_L rows) already uses.
	out[0] = T(0, 0);
	out[1] = T(1, 1);
	out[2] = T(2, 2);
	out[3] = T(0, 1);
	out[4] = T(1, 2);
	out[5] = T(0, 2);
}

void VonMisesField::evaluate(
	Element& e,
	const VectorXd& X0,
	const VectorXd& u,
	double* out) const
{
	// See CauchyStressField::evaluate — cache read, no material call.
	Matrix3d T = e.computeAverageCauchyStress(X0, u);
	double trace = T.trace();
	Matrix3d s = T - (trace / 3.0) * Matrix3d::Identity();
	// s : s  is the Frobenius inner product of the deviator with itself.
	double sds = (s.array() * s.array()).sum();
	out[0] = std::sqrt(1.5 * sds);
}

void MeanOdqvistField::evaluate(
	Element& e,
	const VectorXd& X0,
	const VectorXd& u,
	double* out) const
{
	// computeAverageOdqvist reads the per-GP cache populated by the material
	// during computeInternalForce — no material call, no F recomputation.
	out[0] = e.computeAverageOdqvist(X0, u);
}
