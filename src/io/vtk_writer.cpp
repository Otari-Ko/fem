#include "io/vtk_writer.h"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "element/hex8.h"
#include "element/quad4.h"
#include "element/tet4.h"
#include "element/tri3.h"

namespace {

std::string formatStep(int step)
{
	std::ostringstream oss;
	oss << std::setw(6) << std::setfill('0') << step;
	return oss.str();
}

// Returns (vtkTypeCode, nodesPerCell) for a given element.
std::pair<int, int> vtkCellInfo(const Element& e)
{
	if (dynamic_cast<const Tri3*>(&e))   return {5, 3};
	if (dynamic_cast<const Tet4*>(&e))   return {10, 4};
	if (dynamic_cast<const Quad4*>(&e)) return {9, 4};
	if (dynamic_cast<const Hex8*>(&e))  return {12, 8};
	throw std::runtime_error("VtkWriter: unsupported element type");
}

} // namespace

VtkWriter::VtkWriter(std::string baseDir, std::string baseName)
	: baseDir_(std::move(baseDir)), baseName_(std::move(baseName))
{
	std::filesystem::create_directories(baseDir_);
}

void VtkWriter::writeSnapshot(Mesh& mesh, int step, double t)
{
	std::string fname = baseName_ + "_" + formatStep(step) + ".vtu";
	std::string path = baseDir_ + "/" + fname;
	writeVtu(mesh, path);
	timeSeries_.emplace_back(t, fname);
}

void VtkWriter::writeVtu(Mesh& mesh, const std::string& path) const
{
	std::ofstream os(path);
	if (!os) throw std::runtime_error("VtkWriter: cannot open " + path);
	os << std::scientific << std::setprecision(8);

	int dim = mesh.dim();
	int64_t nNodes = mesh.numNodes();
	const VectorXd& X0 = mesh.X0();
	const VectorXd& u  = mesh.u();
	const VectorXd& v  = mesh.v();

	int64_t nElems = mesh.numElements();

	os << "<?xml version=\"1.0\"?>\n";
	os << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
	os << "<UnstructuredGrid>\n";
	os << "<Piece NumberOfPoints=\"" << nNodes
	   << "\" NumberOfCells=\"" << nElems << "\">\n";

	// Points (always written as 3D; z=0 for 2D meshes).
	os << "<Points>\n";
	os << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
	for (int64_t n = 0; n < nNodes; ++n) {
		double x = X0(dim * n + 0) + u(dim * n + 0);
		double y = X0(dim * n + 1) + u(dim * n + 1);
		double z = (dim == 3) ? (X0(dim * n + 2) + u(dim * n + 2)) : 0.0;
		os << x << " " << y << " " << z << "\n";
	}
	os << "</DataArray>\n";
	os << "</Points>\n";

	// Cells.
	os << "<Cells>\n";
	os << "<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
	for (int64_t e = 0; e < nElems; ++e) {
		for (int nId : mesh.elements()[e]->nodeIds()) {
			os << nId << " ";
		}
		os << "\n";
	}
	os << "</DataArray>\n";

	os << "<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
	int64_t offset = 0;
	for (int64_t e = 0; e < nElems; ++e) {
		offset += mesh.elements()[e]->numNodes();
		os << offset << " ";
	}
	os << "\n</DataArray>\n";

	os << "<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
	for (int64_t e = 0; e < nElems; ++e) {
		auto [code, nn] = vtkCellInfo(*mesh.elements()[e]);
		(void)nn;
		os << code << " ";
	}
	os << "\n</DataArray>\n";
	os << "</Cells>\n";

	// Point data.
	os << "<PointData Vectors=\"Displacement\">\n";
	os << "<DataArray type=\"Float64\" Name=\"Displacement\" NumberOfComponents=\"3\" format=\"ascii\">\n";
	for (int64_t n = 0; n < nNodes; ++n) {
		double ux = u(dim * n + 0);
		double uy = u(dim * n + 1);
		double uz = (dim == 3) ? u(dim * n + 2) : 0.0;
		os << ux << " " << uy << " " << uz << "\n";
	}
	os << "</DataArray>\n";

	os << "<DataArray type=\"Float64\" Name=\"Velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n";
	for (int64_t n = 0; n < nNodes; ++n) {
		double vx = v(dim * n + 0);
		double vy = v(dim * n + 1);
		double vz = (dim == 3) ? v(dim * n + 2) : 0.0;
		os << vx << " " << vy << " " << vz << "\n";
	}
	os << "</DataArray>\n";
	os << "</PointData>\n";

	// Cell data. Each registered OutputField contributes one DataArray. We
	// buffer the numComponents() doubles per element before writing so that
	// the row layout in the .vtu is cell-major (element 0 components,
	// element 1 components, ...).
	if (!cellFields_.empty()) {
		os << "<CellData>\n";
		std::vector<double> buf;
		for (const auto& field : cellFields_) {
			const int nComp = field->numComponents();
			buf.resize(static_cast<size_t>(nComp));
			os << "<DataArray type=\"Float64\" Name=\"" << field->name()
			   << "\" NumberOfComponents=\"" << nComp
			   << "\" format=\"ascii\">\n";
			for (int64_t e = 0; e < nElems; ++e) {
				field->evaluate(*mesh.elements()[e], X0, u, buf.data());
				for (int c = 0; c < nComp; ++c) {
					os << buf[c];
					os << (c + 1 == nComp ? '\n' : ' ');
				}
			}
			os << "</DataArray>\n";
		}
		os << "</CellData>\n";
	}

	os << "</Piece>\n";
	os << "</UnstructuredGrid>\n";
	os << "</VTKFile>\n";
}

void VtkWriter::finalize()
{
	std::string pvdPath = baseDir_ + "/" + baseName_ + ".pvd";
	std::ofstream os(pvdPath);
	if (!os) throw std::runtime_error("VtkWriter: cannot open " + pvdPath);

	os << "<?xml version=\"1.0\"?>\n";
	os << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
	os << "<Collection>\n";
	for (const auto& [t, fname] : timeSeries_) {
		os << "<DataSet timestep=\"" << t << "\" file=\"" << fname << "\"/>\n";
	}
	os << "</Collection>\n";
	os << "</VTKFile>\n";
}
