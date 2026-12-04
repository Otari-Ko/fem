#pragma once

#include <array>
#include <memory>

#include "core/problem_type.h"
#include "element/element_base.h"

// Linear tetrahedron with one integration point at the parent centroid.
// Parent nodes (xi, eta, zeta): (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1).
class Tet4 final : public ElementBase<4, 3> {
public:
	using Base = ElementBase<4, 3>;
	using Base::NMat;
	using Base::DnMat;

	explicit Tet4(const std::array<int, 4>& nodeIds,
		ProblemType problemType = ProblemType::ThreeDimensional);

	void initializeReferenceCache(const VectorXd& X0) override;
	void computeInternalForce(
		const VectorXd& X0, const VectorXd& u, double dt,
		VectorXd& fIntLocal) override;
	void computeLumpedMass(
		const VectorXd& X0, double density, VectorXd& mLocal) const override;
	Matrix3d computeAverageCauchyStress(const VectorXd&, const VectorXd&) override;
	double computeAverageOdqvist(const VectorXd&, const VectorXd&) override;

	// Face order gives outward normals under Tri3Surface's cross product rule.
	static constexpr int NumLocalFaces = 4;
	static constexpr std::array<std::array<int, 3>, 4> FACE_NODES{{
		{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}
	}};

	int numLocalFaces() const override { return NumLocalFaces; }
	std::unique_ptr<SurfaceElement> makeSurfaceElement(
		int localFaceId, const Quadrature& surfaceQuadrature) const override;

private:
	void computeShape(const Vector3d& xi, NMat& N, DnMat& dNdxi) const override;

	double referenceVolume_ = 0.0;
};
