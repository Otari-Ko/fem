#pragma once

#include <array>
#include <memory>

#include "core/problem_type.h"
#include "element/element_base.h"

// Linear triangle with one integration point at the parent centroid.
// Parent nodes (xi, eta): (0, 0), (1, 0), (0, 1).
class Tri3 final : public ElementBase<3, 2> {
public:
	using Base = ElementBase<3, 2>;
	using Base::NMat;
	using Base::DnMat;

	explicit Tri3(const std::array<int, 3>& nodeIds,
		ProblemType problemType = ProblemType::PlaneStrain);

	void initializeReferenceCache(const VectorXd& X0) override;
	void computeInternalForce(
		const VectorXd& X0, const VectorXd& u, double dt,
		VectorXd& fIntLocal) override;
	void computeLumpedMass(
		const VectorXd& X0, double density, VectorXd& mLocal) const override;
	Matrix3d computeAverageCauchyStress(const VectorXd&, const VectorXd&) override;
	double computeAverageOdqvist(const VectorXd&, const VectorXd&) override;

	// Edge order gives outward normals under Line2Surface's clockwise rotation.
	static constexpr int NumLocalFaces = 3;
	static constexpr std::array<std::array<int, 2>, 3> EDGE_NODES{{
		{0, 1}, {1, 2}, {2, 0}
	}};

	int numLocalFaces() const override { return NumLocalFaces; }
	std::unique_ptr<SurfaceElement> makeSurfaceElement(
		int localFaceId, const Quadrature& surfaceQuadrature) const override;

private:
	void computeShape(const Vector3d& xi, NMat& N, DnMat& dNdxi) const override;

	ProblemType problemType_;
	double referenceMeasure_ = 0.0;
	double referenceVolume_ = 0.0;
	double referenceRadius_ = 0.0;
};
