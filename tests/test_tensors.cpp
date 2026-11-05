// Check the imported tensor utilities against isotropic elasticity and
// the project's MARC component order, including all three shear components.

#include <cstdio>
#include <cstdlib>

#include "core/types.h"
#include "core/tensors.h"

// Run the tensor checks without modifying the imported header. Returns
// EXIT_SUCCESS only when the stress contraction and conversions agree.
int main()
{
	std::printf("=== test_tensors ===\n");
	const double lambda = 17.0;
	const double mu = 23.0;
	Matrix6 C6 = Matrix6::Zero();
	C6.block<3, 3>(0, 0).setConstant(lambda);
	C6.diagonal().head<3>().array() += 2.0 * mu;
	C6.diagonal().tail<3>().setConstant(mu);

	Matrix3d E;
	E <<  0.02,  0.005, -0.007,
	      0.005, -0.03,   0.011,
	     -0.007,  0.011,  0.04;
	const Matrix3d expectedStress =
		lambda * E.trace() * Matrix3d::Identity() + 2.0 * mu * E;
	const Matrix3d stress = derToMatrix(E, C6);
	const double stressError = (stress - expectedStress).norm() / expectedStress.norm();

	Vector6 expectedVoigt;
	expectedVoigt << 0.02, -0.03, 0.04, 0.005, 0.011, -0.007;
	const Vector6 voigt = symMatrixToVector(E);
	const double orderError = (voigt - expectedVoigt).cwiseAbs().maxCoeff();
	const double matrixError =
		(vectorToSymMatrix(voigt) - E).cwiseAbs().maxCoeff();
	const double vectorError =
		(symMatrixToVector(vectorToSymMatrix(expectedVoigt)) - expectedVoigt)
			.cwiseAbs().maxCoeff();

	std::printf("  [isotropic contraction] relative error = %.3e\n", stressError);
	std::printf("  [MARC order] max error = %.3e\n", orderError);
	std::printf("  [round trips] matrix error = %.3e, vector error = %.3e\n",
		matrixError, vectorError);
	const bool ok = stressError < 1e-14 && orderError == 0.0
		&& matrixError == 0.0 && vectorError == 0.0;
	std::printf("%s\n", ok ? "PASS" : "FAIL");
	return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
