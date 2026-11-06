#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "core/problem_type.h"
#include "material/material_model.h"
#include "mesh/mesh.h"

// Sorted unique physical-group names at the problem's volume dimension
// (2 for planar/axisymmetric, 3 for three-dimensional). Reject dim mismatch.
std::vector<std::string> readGmshVolumeGroupNames(
	const std::string& path, ProblemType problemType);

// Read a Gmsh ASCII .msh file (format version 4.x) and return a fully
// populated Mesh.
//
// Supported element types:
//   * 2D meshes  — Quad4 volume elements (Gmsh type 3); boundary line2
//                  elements (type 1) become facets.
//   * 3D meshes  — Hex8 volume elements (Gmsh type 5); boundary quad4
//                  elements (type 3) become facets.
// Mesh dimensionality is inferred from the elements present (any Hex8
// implies 3D, otherwise 2D). Other element types are rejected.
//
// Each Gmsh PhysicalGroup becomes:
//   * a node set holding the unique nodes that belong to its entities;
//   * a facet set, additionally, when the group sits on a boundary entity
//     (dim == meshDim - 1). Each Facet is mapped onto its parent volume
//     element + element-local face index.
//
// Parameters:
//   path                  — path to the .msh file.
//   problemType           — kinematic assumption for Quad4; ignored in 3D.
//   material              — shared material applied at every Gauss point.
//   density               — reference mass density rho_0 of the body, in
//                           SI kg/m^3. Single scalar for the whole mesh
//                           (see Mesh::density()).
//   hourglassStiffness    — Ganzenmueller penalty (Pa); only used with
//                           reduced (1-point) quadrature.
//   useReducedIntegration — true ⇒ 1 Gauss point + hourglass control;
//                           false ⇒ 2x2 (Quad4) / 2x2x2 (Hex8) full
//                           integration (hourglassStiffness must be 0).
//
// Throws std::runtime_error on malformed input or unsupported element
// types, and std::invalid_argument for option mismatches.
Mesh readGmshMesh(
	const std::string& path,
	ProblemType problemType,
	std::shared_ptr<MaterialModel> material,
	double density,
	double hourglassStiffness = 0.0,
	bool useReducedIntegration = true);

// Multi-material overload.
//
// Bind each element to a material chosen by the name of its Gmsh
// PhysicalGroup at volume dimension (PhysicalSurface for 2D meshes,
// PhysicalVolume for 3D meshes). The JSON key in `"materials"` MUST match
// a PhysicalGroup name byte-for-byte — that name match IS the binding.
//
// Validation (all are runtime_errors with a clear message):
//   * Every Gmsh volume PhysicalGroup must find a material in the map.
//   * Every entry in the map must match some volume PhysicalGroup.
//   * Every volume element must belong to some volume PhysicalGroup.
//
// Parameters:
//   materialsByName — map from PhysicalGroup name to the constitutive
//                     model that region uses; every shared_ptr must be
//                     non-null. Must contain at least 1 entry.
//   (other parameters identical to the single-material overload above.)
Mesh readGmshMesh(
	const std::string& path,
	ProblemType problemType,
	const std::map<std::string, std::shared_ptr<MaterialModel>>& materialsByName,
	double density,
	double hourglassStiffness = 0.0,
	bool useReducedIntegration = true);
