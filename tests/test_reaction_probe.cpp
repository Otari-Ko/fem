// Verify the reaction-force/displacement probe pipeline end-to-end.
//
// Single Quad4 in plane strain, NeoHookean. Left face fixed in x; the
// right face is driven by a ramp in x via prescribed Dirichlet BC. We
// install a TimeSeriesRecorder with one ReactionForceProbe and one
// DisplacementProbe on the right face, run the solver, then re-parse the
// emitted CSV and verify:
//   (1) the file exists, has the expected header columns, and one row
//       per step (plus the initial-state row at step 0);
//   (2) at the final step, the recorded displacement matches the driven
//       ramp value;
//   (3) at the final step, the recorded reaction force matches the value
//       we get from a direct probe (independent assembly with the same
//       displacement), to machine precision.
//
// (3) is the meaningful check — it confirms that what the recorder
// captured in StepContext::fInt is the same fInt the solver actually
// used at the very same step, not stale or off-by-one data.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "assembler/serial_assembler.h"
#include "core/types.h"
#include "element/quad4.h"
#include "io/time_probe.h"
#include "io/time_series_recorder.h"
#include "material/neo_hookean.h"
#include "mesh/mesh.h"
#include "quadrature/quadrature_rules.h"
#include "solver/explicit_cd.h"

namespace fs = std::filesystem;

namespace {

struct CsvRow {
	int step;
	double t;
	std::vector<double> values;
};

std::vector<std::string> splitCsv(const std::string& line)
{
	std::vector<std::string> out;
	std::string field;
	for (char c : line) {
		if (c == ',') {
			out.push_back(std::move(field));
			field.clear();
		} else {
			field.push_back(c);
		}
	}
	out.push_back(std::move(field));
	return out;
}

std::pair<std::vector<std::string>, std::vector<CsvRow>> readCsv(
	const fs::path& path)
{
	std::ifstream f(path);
	if (!f) throw std::runtime_error("cannot open " + path.string());

	std::string headerLine;
	std::getline(f, headerLine);
	std::vector<std::string> header = splitCsv(headerLine);

	std::vector<CsvRow> rows;
	std::string line;
	while (std::getline(f, line)) {
		if (line.empty()) continue;
		auto cells = splitCsv(line);
		CsvRow r;
		r.step = std::stoi(cells[0]);
		r.t    = std::stod(cells[1]);
		for (std::size_t i = 2; i < cells.size(); ++i) {
			r.values.push_back(std::stod(cells[i]));
		}
		rows.push_back(std::move(r));
	}
	return {std::move(header), std::move(rows)};
}

} // namespace

int main()
{
	// --- Geometry: unit Quad4, plane strain ---
	const double mu = 3.846e5;
	const double k  = 8.333e5;
	const double rho = 1000.0;
	auto material = std::make_shared<NeoHookean>(mu, k);

	VectorXd X0(8);
	X0 << 0.0, 0.0,  1.0, 0.0,  1.0, 1.0,  0.0, 1.0;

	std::vector<std::unique_ptr<Element>> elements;
	elements.push_back(std::make_unique<Quad4>(
		std::array<int, 4>{0, 1, 2, 3},
		quadratureQuad2x2(),
		ProblemType::PlaneStrain));

	Mesh mesh(/*dim=*/2, X0, std::move(elements), material, rho);

	// --- BCs: left face fixed in x; right face driven by ramp in x ---
	const double uMax = 0.05;
	const double tEnd = 5e-3;
	const double dt   = 5e-6;
	const int nSteps  = static_cast<int>(std::ceil(tEnd / dt));

	BoundaryConditions bcs;
	// Left face: nodes 0 and 3 — fix u_x AND u_y (avoid rigid-body motion).
	bcs.fixedDofs.push_back(0);
	bcs.fixedDofs.push_back(1);
	bcs.fixedDofs.push_back(6);
	bcs.fixedDofs.push_back(7);
	// Also pin u_y on the right face — keep it horizontal so the test is a
	// pure uniaxial-stretch problem.
	bcs.fixedDofs.push_back(3);
	bcs.fixedDofs.push_back(5);

	auto ramp = [tEnd, uMax](double t) {
		double tr = t / tEnd;
		if (tr > 1.0) tr = 1.0;
		return uMax * tr;
	};
	bcs.prescribedDisp.push_back({/*dof=*/2, ramp});   // node 1 u_x
	bcs.prescribedDisp.push_back({/*dof=*/4, ramp});   // node 2 u_x

	TimeStepping ts;
	ts.dt   = dt;
	ts.tEnd = tEnd;

	SerialAssembler assembler;
	ExplicitCDSolver solver(mesh, assembler, std::move(bcs), ts);

	// --- Probes: x-reaction and x-displacement on the right face ---
	const fs::path csvPath = fs::temp_directory_path() / "test_reaction_probe.csv";
	std::vector<std::unique_ptr<TimeProbe>> probes;
	probes.push_back(std::make_unique<ReactionForceProbe>(
		"F_right_x", std::vector<int>{2, 4}));
	probes.push_back(std::make_unique<DisplacementProbe>(
		"u_right_x", std::vector<int>{2, 4}));
	solver.addObserver(std::make_shared<TimeSeriesRecorder>(
		std::move(probes), csvPath, /*everyNSteps=*/1));

	solver.run();

	// --- (1) CSV layout ---
	auto [header, rows] = readCsv(csvPath);
	int failures = 0;
	if (header.size() != 4 || header[0] != "step" || header[1] != "t"
		|| header[2] != "F_right_x" || header[3] != "u_right_x") {
		std::printf("FAIL: header = ");
		for (const auto& h : header) std::printf("'%s' ", h.c_str());
		std::printf("\n");
		++failures;
	}
	if (rows.size() != static_cast<std::size_t>(nSteps) + 1) {
		std::printf("FAIL: row count = %zu, expected %d\n",
			rows.size(), nSteps + 1);
		++failures;
	}

	// --- (2) last-row displacement matches the ramp ---
	const auto& last = rows.back();
	const double uCsv = last.values[1];
	const double uExpected = uMax;
	if (std::abs(uCsv - uExpected) > 1e-12 * uExpected) {
		std::printf("FAIL: final u_right_x in CSV = %.6e, expected %.6e\n",
			uCsv, uExpected);
		++failures;
	}

	// --- (3) reaction matches a direct probe at the same final state ---
	VectorXd fInt;
	assembler.assembleInternalForce(mesh, 0.0, fInt);
	const double fxRef = fInt(2) + fInt(4);
	const double fxCsv = last.values[0];
	// Tolerance: the CSV value came from the SAME fInt the solver computed
	// at the final step, so they should agree bit-for-bit. Allow some
	// rounding from CSV double serialization (precision ~ 1e-15 relative).
	const double scale = std::max(std::abs(fxRef), 1.0);
	if (std::abs(fxCsv - fxRef) > 1e-10 * scale) {
		std::printf("FAIL: final F_right_x in CSV = %.6e, "
			"direct probe = %.6e, diff = %.3e\n",
			fxCsv, fxRef, std::abs(fxCsv - fxRef));
		++failures;
	}

	std::printf("test_reaction_probe: %s  (rows=%zu, F=%.3e, u=%.3e)\n",
		failures == 0 ? "PASS" : "FAIL", rows.size(), fxCsv, uCsv);
	fs::remove(csvPath);

	return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
