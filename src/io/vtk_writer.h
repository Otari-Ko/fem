#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "core/types.h"
#include "io/output_field.h"
#include "mesh/mesh.h"

// Writes ParaView-compatible output:
//   - One `.vtu` (VTK XML Unstructured Grid, ASCII) per saved time step.
//   - One `.pvd` collection file that lists every snapshot with its time
//     stamp, so ParaView can play the series as an animation.
//
// Supports Quad4 (VTK cell type 9) and Hex8 (VTK cell type 12). 2D meshes
// are written with z = 0 so ParaView handles them as planar 3D grids.
class VtkWriter {
public:
	// Configure output location.
	//   baseDir   — directory for `.vtu` / `.pvd` files. Created if missing.
	//   baseName  — filename stem; snapshots become baseName_NNNNNN.vtu and
	//               the collection file becomes baseName.pvd.
	VtkWriter(std::string baseDir, std::string baseName);

	// Write a single snapshot and append it to the internal time-series
	// index. `step` controls the filename suffix; `t` is the timestamp
	// recorded in the `.pvd`. Mesh is taken by non-const reference because
	// CellData fields drive Element::computeAverageCauchyStress which
	// probes the material with a mutable MaterialState (see OutputField).
	void writeSnapshot(Mesh& mesh, int step, double t);

	// Register the list of cell-centered fields to emit as <CellData> in
	// every subsequent .vtu. Pass an empty vector (or do not call this
	// method) to skip CellData entirely. Ownership of the fields is
	// transferred to the writer.
	void setCellFields(std::vector<std::unique_ptr<OutputField>> fields)
	{
		cellFields_ = std::move(fields);
	}

	// Flush the `.pvd` collection file referencing every snapshot recorded
	// so far. Call this once after the simulation loop exits.
	void finalize();

private:
	// Target directory (absolute or relative to the process CWD).
	std::string baseDir_;

	// Filename stem used for both the `.vtu` snapshots and the `.pvd`.
	std::string baseName_;

	// Recorded snapshots: (time, relative vtu filename). Populated by
	// writeSnapshot; consumed by finalize when it writes the collection.
	std::vector<std::pair<double, std::string>> timeSeries_;

	// Cell-centered fields emitted as <CellData> entries. Empty by default.
	std::vector<std::unique_ptr<OutputField>> cellFields_;

	// Write one `.vtu` file to `path` for the given mesh snapshot. Emits
	// points (current config), cells (connectivity / offsets / types),
	// per-point data (Displacement, Velocity), and per-cell data for each
	// registered OutputField.
	void writeVtu(Mesh& mesh, const std::string& path) const;
};
