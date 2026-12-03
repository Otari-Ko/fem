#pragma once

#include <array>

#include "surface/surface_element_base.h"

class Tri3Surface final : public SurfaceElementBase<3, 2, 3> {
public:
	Tri3Surface(const std::array<int, 3>& nodeIds, const Quadrature& quadrature);

	void computePressureForce(
		const VectorXd& X0, const VectorXd& u, double pressure,
		VectorXd& fLocal) const override;

private:
	void evaluateShape(const Vector3d& xi, NMat& N, DnMat& dNdxi) const override;
};
