// Multi-element regression: 2x2x2 Hex8 grid under laterally-confined
// uniaxial extension (iso-vol Neo-Hookean).
//
// 8 Hex8 elements on 3x3x3 = 27 nodes. Every DOF is prescribed to the
// affine field consistent with F = diag(lambda_1, 1, 1) — longitudinal
// stretch in x, lateral DOFs held at zero displacement. Under these fully
// kinematically-determined BCs the face reactions must match the analytical
// Pk1st components to machine precision.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/hex8.h"
#include "io/vtk_snapshot_observer.h"
#include "io/vtk_writer.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

int main()
{
	const double mu  = 3.846e5;   // nu = 0.3, E = 1e6 equivalent
	const double kBulk = 8.333e5; // bulk modulus (local name avoids clash
	                              // with the k loop index used below)
	const double rho = 1000.0;
	auto material = std::make_shared<NeoHookean>(mu, kBulk);

	// 2x2x2 grid on unit cube with 3x3x3 = 27 nodes.
	// Node index = k*N*N + j*N + i.
	constexpr int N = 3;
	constexpr int numNodes = N * N * N;
	auto nodeIdx = [](int i, int j, int k) { return k * N * N + j * N + i; };

	VectorXd X0(3 * numNodes);
	for (int k = 0; k < N; ++k) {
		for (int j = 0; j < N; ++j) {
			for (int i = 0; i < N; ++i) {
				int nId = nodeIdx(i, j, k);
				X0(3 * nId + 0) = static_cast<double>(i) / (N - 1);
				X0(3 * nId + 1) = static_cast<double>(j) / (N - 1);
				X0(3 * nId + 2) = static_cast<double>(k) / (N - 1);
			}
		}
	}

	Quadrature quad = quadratureHex1Pt();
	const double kHg = 0.01 * mu;
	std::vector<std::unique_ptr<Element>> elements;
	for (int k = 0; k < N - 1; ++k) {
		for (int j = 0; j < N - 1; ++j) {
			for (int i = 0; i < N - 1; ++i) {
				std::array<int, 8> conn = {
					nodeIdx(i    , j    , k    ),
					nodeIdx(i + 1, j    , k    ),
					nodeIdx(i + 1, j + 1, k    ),
					nodeIdx(i    , j + 1, k    ),
					nodeIdx(i    , j    , k + 1),
					nodeIdx(i + 1, j    , k + 1),
					nodeIdx(i + 1, j + 1, k + 1),
					nodeIdx(i    , j + 1, k + 1)
				};
				elements.push_back(std::make_unique<Hex8>(conn, quad, kHg));
			}
		}
	}
	Mesh mesh(/*dim=*/3, X0, std::move(elements), material, rho);

	const double lambda1 = 1.5;

	// Fully kinematic BCs: dt only sets the ramp resolution.
	const double dt = 1.0e-3;
	const int nSteps = 1000;
	const double tEnd = nSteps * dt;

	const double vPullX = (lambda1 - 1.0) / tEnd;

	// Prescribe every nodal DOF. x gets the affine ramp; y and z are pinned.
	BoundaryConditions bcs;
	for (int nId = 0; nId < numNodes; ++nId) {
		double X = X0(3 * nId + 0);
		double vx = vPullX * X;
		bcs.prescribedDisp.push_back({3 * nId + 0, [vx](double t) { return vx * t; }});
		bcs.fixedDofs.push_back(3 * nId + 1);
		bcs.fixedDofs.push_back(3 * nId + 2);
	}

	TimeStepping ts;
	ts.dt = dt;
	ts.tEnd = tEnd;

	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

	VtkWriter writer("output/uniaxial_multi_3d", "uniaxial_multi_3d");
	solver.addObserver(std::make_shared<VtkSnapshotObserver>(
		std::move(writer), /*everyNSteps=*/50));
	solver.run();

	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);

	// Right-face reaction: i = N-1, all j, k.
	double Pk1st11_sim = 0.0;
	for (int k = 0; k < N; ++k) {
		for (int j = 0; j < N; ++j) {
			int nId = nodeIdx(N - 1, j, k);
			Pk1st11_sim += fInt(3 * nId + 0);
		}
	}
	// Top-face reaction: j = N-1.
	double Pk1st22_sim = 0.0;
	for (int k = 0; k < N; ++k) {
		for (int i = 0; i < N; ++i) {
			int nId = nodeIdx(i, N - 1, k);
			Pk1st22_sim += fInt(3 * nId + 1);
		}
	}
	// Front-face reaction: k = N-1.
	double Pk1st33_sim = 0.0;
	for (int j = 0; j < N; ++j) {
		for (int i = 0; i < N; ++i) {
			int nId = nodeIdx(i, j, N - 1);
			Pk1st33_sim += fInt(3 * nId + 2);
		}
	}

	// Analytical Pk1st for F = diag(lambda_1, 1, 1).
	const double L = lambda1;
	const double L2 = L * L;
	const double Pk2nd11 = (2.0 * mu / 3.0) * std::pow(L, -8.0 / 3.0) * (L2 - 1.0)
	                    + (kBulk / 10.0) * (std::pow(L, 3.0) - std::pow(L, -7.0));
	const double Pk1st11_analytical = L * Pk2nd11;

	const double Pk2ndLat = -(mu / 3.0) * std::pow(L, -2.0 / 3.0) * (L2 - 1.0)
	                     + (kBulk / 10.0) * (std::pow(L, 5.0) - std::pow(L, -5.0));
	const double Pk1stLat_analytical = Pk2ndLat;

	double relError11 = std::abs(Pk1st11_sim - Pk1st11_analytical)
	                  / std::abs(Pk1st11_analytical);
	double relError22 = std::abs(Pk1st22_sim - Pk1stLat_analytical)
	                  / std::abs(Pk1stLat_analytical);
	double relError33 = std::abs(Pk1st33_sim - Pk1stLat_analytical)
	                  / std::abs(Pk1stLat_analytical);

	std::printf("=== test_uniaxial_multi_3d (2x2x2 Hex8 grid, lateral-confined) ===\n");
	std::printf("  num elements        = %ld\n", static_cast<long>(mesh.numElements()));
	std::printf("  num nodes           = %ld\n", static_cast<long>(mesh.numNodes()));
	std::printf("  lambda_1            = %.4f\n", lambda1);
	std::printf("  Pk1st_11 analyt.    = %.6e\n", Pk1st11_analytical);
	std::printf("  Pk1st_11 simulated  = %.6e\n", Pk1st11_sim);
	std::printf("  Pk1st_22 analyt.    = %.6e\n", Pk1stLat_analytical);
	std::printf("  Pk1st_22 simulated  = %.6e\n", Pk1st22_sim);
	std::printf("  Pk1st_33 simulated  = %.6e\n", Pk1st33_sim);
	std::printf("  rel error 11/22/33  = %.3e / %.3e / %.3e\n",
		relError11, relError22, relError33);

	const double tol = 1.0e-12;
	if (relError11 > tol || relError22 > tol || relError33 > tol) {
		std::printf("FAIL: stress error exceeds tol %.1e\n", tol);
		return EXIT_FAILURE;
	}
	std::printf("PASS\n");
	return EXIT_SUCCESS;
}
