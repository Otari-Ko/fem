// Unit tests for HourglassGanzenmueller stabilizer.
//
// Verifies two classes of properties:
//
// 1. AFFINE INVARIANCE. For any deformation whose gradient F is exactly the
//    element-center gradient (translations, rigid rotations, uniform
//    stretches, and arbitrary combinations), the hourglass contribution
//    must be exactly zero. This is what makes the method safe to apply
//    without altering physical behavior under any true affine deformation.
//
// 2. HOURGLASS MODE DETECTION. For a pure hourglass mode (zero gradient
//    at center but non-zero nodal deviations), the returned force must
//    equal k_hg * (xcur - X) at each node and point opposite to the
//    hourglass displacement, pulling nodes back toward the affine pattern.

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include <Eigen/Dense>

#include "core/types.h"
#include "element/hourglass_ganzenmueller.h"

namespace {

struct Failures {
	int count = 0;

	void check(const char* name, double err, double tol)
	{
		if (err > tol) {
			std::printf("  FAIL: %-52s err %.3e > tol %.1e\n", name, err, tol);
			++count;
		} else {
			std::printf("  ok:   %-52s err %.3e\n", name, err);
		}
	}
};

Eigen::Matrix<double, 4, 2> quad4Ref()
{
	Eigen::Matrix<double, 4, 2> X;
	X << 0.0, 0.0,
	     1.0, 0.0,
	     1.0, 1.0,
	     0.0, 1.0;
	return X;
}

Eigen::Matrix<double, 8, 3> hex8Ref()
{
	Eigen::Matrix<double, 8, 3> X;
	X << 0.0, 0.0, 0.0,
	     1.0, 0.0, 0.0,
	     1.0, 1.0, 0.0,
	     0.0, 1.0, 0.0,
	     0.0, 0.0, 1.0,
	     1.0, 0.0, 1.0,
	     1.0, 1.0, 1.0,
	     0.0, 1.0, 1.0;
	return X;
}

void testQuad4(Failures& f)
{
	std::printf("Quad4 (Dim=2, NumNodes=4):\n");
	const double k_hg = 1.0;
	HourglassGanzenmueller<2, 4> hg(k_hg);
	const Eigen::Matrix<double, 4, 2> Xref = quad4Ref();
	const double tolZero = 1.0e-14;

	// --- Test 1: no deformation (xcur = Xref, F = I). Expect err = 0. ---
	{
		auto xcur = Xref;
		Eigen::Matrix2d F = Eigen::Matrix2d::Identity();
		auto fHg = hg.computeContribution(Xref, xcur, F);
		f.check("zero deformation -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 2: pure translation. ---
	{
		Eigen::Matrix<double, 4, 2> xcur = Xref;
		xcur.col(0).array() += 0.5;
		xcur.col(1).array() += 0.3;
		Eigen::Matrix2d F = Eigen::Matrix2d::Identity();
		auto fHg = hg.computeContribution(Xref, xcur, F);
		f.check("pure translation -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 3: pure rotation about the origin. ---
	// xcur^I_row = X^I_row * R^T (i.e. each row rotated).
	{
		const double theta = 0.7;
		Eigen::Matrix2d R;
		R << std::cos(theta), -std::sin(theta),
		     std::sin(theta),  std::cos(theta);
		Eigen::Matrix<double, 4, 2> xcur = Xref * R.transpose();
		auto fHg = hg.computeContribution(Xref, xcur, R);
		f.check("pure rotation -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 4: uniform stretch F = diag(1.5, 0.8). ---
	{
		Eigen::Matrix2d F;
		F << 1.5, 0.0,
		     0.0, 0.8;
		Eigen::Matrix<double, 4, 2> xcur = Xref * F.transpose();
		auto fHg = hg.computeContribution(Xref, xcur, F);
		f.check("uniform stretch -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 5: combined rotation + stretch + translation. ---
	{
		const double theta = 0.4;
		Eigen::Matrix2d R;
		R << std::cos(theta), -std::sin(theta),
		     std::sin(theta),  std::cos(theta);
		Eigen::Matrix2d S;
		S << 1.2, 0.0,
		     0.0, 0.9;
		Eigen::Matrix2d F = R * S;
		Eigen::Matrix<double, 4, 2> xcur = Xref * F.transpose();
		xcur.col(0).array() += 2.0;
		xcur.col(1).array() += -1.0;
		auto fHg = hg.computeContribution(Xref, xcur, F);
		f.check("combined affine motion -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 6: pure hourglass mode in x (pattern +,-,+,-).
	// u_x^I = delta * gamma^I with gamma = (+1, -1, +1, -1).
	// Expected f_hg = k_hg * (+delta, 0, -delta, 0, +delta, 0, -delta, 0)
	// (nodes counter-clockwise from lower-left). F at center = I because
	// the hourglass shape function xi*eta vanishes at xi=eta=0 and its
	// derivatives there are also zero. ---
	{
		const double delta = 0.1;
		Eigen::Matrix<double, 4, 2> xcur = Xref;
		xcur(0, 0) += +delta;
		xcur(1, 0) += -delta;
		xcur(2, 0) += +delta;
		xcur(3, 0) += -delta;
		Eigen::Matrix2d F = Eigen::Matrix2d::Identity();
		auto fHg = hg.computeContribution(Xref, xcur, F);

		Eigen::Matrix<double, 8, 1> expected;
		expected << +delta, 0, -delta, 0, +delta, 0, -delta, 0;
		expected *= k_hg;

		double err = (fHg - expected).cwiseAbs().maxCoeff();
		f.check("hourglass x-mode -> f_hg matches expected", err, tolZero);
	}

	// --- Test 7: net force zero (self-equilibrated) on the hourglass mode. ---
	{
		const double delta = 0.1;
		Eigen::Matrix<double, 4, 2> xcur = Xref;
		xcur(0, 0) += +delta;
		xcur(1, 0) += -delta;
		xcur(2, 0) += +delta;
		xcur(3, 0) += -delta;
		Eigen::Matrix2d F = Eigen::Matrix2d::Identity();
		auto fHg = hg.computeContribution(Xref, xcur, F);

		double sumFx = fHg(0) + fHg(2) + fHg(4) + fHg(6);
		double sumFy = fHg(1) + fHg(3) + fHg(5) + fHg(7);
		f.check("hourglass sum fx = 0 (self-equilibrated)",
			std::abs(sumFx), tolZero);
		f.check("hourglass sum fy = 0 (self-equilibrated)",
			std::abs(sumFy), tolZero);
	}
}

void testHex8(Failures& f)
{
	std::printf("\nHex8 (Dim=3, NumNodes=8):\n");
	const double k_hg = 1.0;
	HourglassGanzenmueller<3, 8> hg(k_hg);
	const Eigen::Matrix<double, 8, 3> Xref = hex8Ref();
	const double tolZero = 1.0e-14;

	// --- Test 1: no deformation. ---
	{
		auto xcur = Xref;
		Eigen::Matrix3d F = Eigen::Matrix3d::Identity();
		auto fHg = hg.computeContribution(Xref, xcur, F);
		f.check("zero deformation -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 2: translation. ---
	{
		Eigen::Matrix<double, 8, 3> xcur = Xref;
		xcur.col(0).array() += 0.5;
		xcur.col(1).array() += 0.3;
		xcur.col(2).array() += 0.2;
		Eigen::Matrix3d F = Eigen::Matrix3d::Identity();
		auto fHg = hg.computeContribution(Xref, xcur, F);
		f.check("pure translation -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 3: rotation about the z-axis. ---
	{
		const double theta = 0.7;
		Eigen::Matrix3d R;
		R << std::cos(theta), -std::sin(theta), 0.0,
		     std::sin(theta),  std::cos(theta), 0.0,
		     0.0,              0.0,             1.0;
		Eigen::Matrix<double, 8, 3> xcur = Xref * R.transpose();
		auto fHg = hg.computeContribution(Xref, xcur, R);
		f.check("pure rotation (z-axis) -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 4: uniform stretch F = diag(1.3, 0.9, 1.1). ---
	{
		Eigen::Matrix3d F;
		F << 1.3, 0.0, 0.0,
		     0.0, 0.9, 0.0,
		     0.0, 0.0, 1.1;
		Eigen::Matrix<double, 8, 3> xcur = Xref * F.transpose();
		auto fHg = hg.computeContribution(Xref, xcur, F);
		f.check("uniform stretch -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 5: combined affine (rotation + stretch + translation). ---
	{
		const double theta = 0.3;
		Eigen::Matrix3d R;
		R << std::cos(theta), -std::sin(theta), 0.0,
		     std::sin(theta),  std::cos(theta), 0.0,
		     0.0,              0.0,             1.0;
		Eigen::Matrix3d S;
		S << 1.2, 0.0,  0.0,
		     0.0, 0.85, 0.0,
		     0.0, 0.0,  1.05;
		Eigen::Matrix3d F = R * S;
		Eigen::Matrix<double, 8, 3> xcur = Xref * F.transpose();
		xcur.col(0).array() += 1.0;
		xcur.col(1).array() += -0.5;
		xcur.col(2).array() += 0.7;
		auto fHg = hg.computeContribution(Xref, xcur, F);
		f.check("combined rotation+stretch+trans -> f_hg = 0",
			fHg.cwiseAbs().maxCoeff(), tolZero);
	}

	// --- Test 6: hourglass mode in x direction with eta*zeta pattern.
	// Node signs (VTK ordering) for eta*zeta:
	//   0:(-,-,-):+  1:(+,-,-):+  2:(+,+,-):-  3:(-,+,-):-
	//   4:(-,-,+):-  5:(+,-,+):-  6:(+,+,+):+  7:(-,+,+):+
	// F at center = I (eta*zeta and its derivatives vanish at the center).
	{
		const double delta = 0.1;
		const double signs[8] = {+1, +1, -1, -1, -1, -1, +1, +1};
		Eigen::Matrix<double, 8, 3> xcur = Xref;
		for (int I = 0; I < 8; ++I) {
			xcur(I, 0) += signs[I] * delta;
		}
		Eigen::Matrix3d F = Eigen::Matrix3d::Identity();
		auto fHg = hg.computeContribution(Xref, xcur, F);

		Eigen::Matrix<double, 24, 1> expected =
			Eigen::Matrix<double, 24, 1>::Zero();
		for (int I = 0; I < 8; ++I) {
			expected(3 * I + 0) = k_hg * signs[I] * delta;
		}
		double err = (fHg - expected).cwiseAbs().maxCoeff();
		f.check("hourglass eta*zeta mode in x -> f_hg matches",
			err, tolZero);

		double sumFx = 0.0, sumFy = 0.0, sumFz = 0.0;
		for (int I = 0; I < 8; ++I) {
			sumFx += fHg(3 * I + 0);
			sumFy += fHg(3 * I + 1);
			sumFz += fHg(3 * I + 2);
		}
		f.check("hourglass sum fx = 0", std::abs(sumFx), tolZero);
		f.check("hourglass sum fy = 0", std::abs(sumFy), tolZero);
		f.check("hourglass sum fz = 0", std::abs(sumFz), tolZero);
	}
}

} // namespace

int main()
{
	std::printf("=== test_hourglass ===\n\n");
	Failures f;
	testQuad4(f);
	testHex8(f);
	std::printf("\n%s: %d failure(s)\n",
		f.count == 0 ? "PASS" : "FAIL", f.count);
	return f.count == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
