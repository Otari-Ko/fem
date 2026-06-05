// Multi-element regression: 2x2 Quad4 grid under laterally-confined
// uniaxial extension (plane strain, iso-vol Neo-Hookean).
//
// Mirrors test_uniaxial_2d but on a 3x3-node / 4-element mesh: every node
// is prescribed the exact affine displacement consistent with
// F = diag(lambda_1, 1, 1), so the simulation is a pure kinematic
// advancement (no free DOFs, no dynamic modes, no hourglass excitation).
// Cross-element reactions on the right and top faces must match the
// analytical Pk1st components to machine precision — same values as the
// single-element test.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/quad4.h"
#include "io/vtk_snapshot_observer.h"
#include "io/vtk_writer.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

int main()
{
	const double mu  = 3.846e5;   // nu = 0.3, E = 1e6 equivalent
	const double k   = 8.333e5;
	const double rho = 1000.0;
	auto material = std::make_shared<NeoHookean>(mu, k);

	// 2x2 grid on unit square [0,1]^2 with 3x3 = 9 nodes.
	// Node index = j*N + i for i,j in {0..N-1}.
	constexpr int N = 3;
	constexpr int numNodes = N * N;
	VectorXd X0(2 * numNodes);
	for (int j = 0; j < N; ++j) {
		for (int i = 0; i < N; ++i) {
			int nId = j * N + i;
			X0(2 * nId + 0) = static_cast<double>(i) / (N - 1);
			X0(2 * nId + 1) = static_cast<double>(j) / (N - 1);
		}
	}

	Quadrature quad = quadratureQuad1Pt();
	const double kHg = 0.01 * mu;
	std::vector<std::unique_ptr<Element>> elements;
	for (int j = 0; j < N - 1; ++j) {
		for (int i = 0; i < N - 1; ++i) {
			std::array<int, 4> conn = {
				j * N + i,
				j * N + i + 1,
				(j + 1) * N + i + 1,
				(j + 1) * N + i
			};
			elements.push_back(std::make_unique<Quad4>(conn, quad,
				ProblemType::PlaneStrain, kHg));
		}
	}
	Mesh mesh(/*dim=*/2, X0, std::move(elements), material, rho);

	// Target longitudinal stretch; lateral held at 1 (confined).
	const double lambda1 = 1.5;

	// Fully kinematic BCs: dt only sets the ramp resolution.
	const double dt = 1.0e-3;
	const int nSteps = 1000;
	const double tEnd = nSteps * dt;

	// Affine field: u_x(X, t) = (lambda_1 - 1) X t/tEnd, u_y(X, t) = 0.
	// Every nodal DOF is prescribed.
	const double vPullX = (lambda1 - 1.0) / tEnd;

	BoundaryConditions bcs;
	for (int nId = 0; nId < numNodes; ++nId) {
		double X = X0(2 * nId + 0);
		double vx = vPullX * X;
		bcs.prescribedDisp.push_back({2 * nId + 0, [vx](double t) { return vx * t; }});
		bcs.fixedDofs.push_back(2 * nId + 1);  // lateral confinement
	}

	TimeStepping ts;
	ts.dt = dt;
	ts.tEnd = tEnd;

	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

	VtkWriter writer("output/uniaxial_multi_2d", "uniaxial_multi_2d");
	solver.addObserver(std::make_shared<VtkSnapshotObserver>(
		std::move(writer), /*everyNSteps=*/50));
	solver.run();

	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);

	// Right-face reaction: sum of x-components over i = N-1.
	double Pk1st11_sim = 0.0;
	for (int j = 0; j < N; ++j) {
		int nId = j * N + (N - 1);
		Pk1st11_sim += fInt(2 * nId + 0);
	}
	// Top-face reaction: sum of y-components over j = N-1.
	double Pk1st22_sim = 0.0;
	for (int i = 0; i < N; ++i) {
		int nId = (N - 1) * N + i;
		Pk1st22_sim += fInt(2 * nId + 1);
	}

	// Analytical stress for F = diag(lambda_1, 1, 1).
	const double L = lambda1;
	const double L2 = L * L;
	const double Pk2nd11 = (2.0 * mu / 3.0) * std::pow(L, -8.0 / 3.0) * (L2 - 1.0)
	                    + (k / 10.0) * (std::pow(L, 3.0) - std::pow(L, -7.0));
	const double Pk1st11_analytical = L * Pk2nd11;

	const double Pk2nd22 = -(mu / 3.0) * std::pow(L, -2.0 / 3.0) * (L2 - 1.0)
	                    + (k / 10.0) * (std::pow(L, 5.0) - std::pow(L, -5.0));
	const double Pk1st22_analytical = Pk2nd22;

	double relError11 = std::abs(Pk1st11_sim - Pk1st11_analytical)
	                  / std::abs(Pk1st11_analytical);
	double relError22 = std::abs(Pk1st22_sim - Pk1st22_analytical)
	                  / std::abs(Pk1st22_analytical);

	std::printf("=== test_uniaxial_multi_2d (2x2 Quad4 grid, lateral-confined) ===\n");
	std::printf("  num elements        = %ld\n", static_cast<long>(mesh.numElements()));
	std::printf("  num nodes           = %ld\n", static_cast<long>(mesh.numNodes()));
	std::printf("  lambda_1            = %.4f\n", lambda1);
	std::printf("  Pk1st_11 analyt.    = %.6e\n", Pk1st11_analytical);
	std::printf("  Pk1st_11 simulated  = %.6e\n", Pk1st11_sim);
	std::printf("  Pk1st_22 analyt.    = %.6e\n", Pk1st22_analytical);
	std::printf("  Pk1st_22 simulated  = %.6e\n", Pk1st22_sim);
	std::printf("  rel error 11 / 22   = %.3e / %.3e\n", relError11, relError22);

	const double tol = 1.0e-12;
	if (relError11 > tol || relError22 > tol) {
		std::printf("FAIL: stress error exceeds tol %.1e\n", tol);
		return EXIT_FAILURE;
	}
	std::printf("PASS\n");
	return EXIT_SUCCESS;
}
