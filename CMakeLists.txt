cmake_minimum_required(VERSION 3.16)
project(fem_solver CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
	set(CMAKE_BUILD_TYPE Release)
endif()

add_compile_options(-Wall -Wextra -Wpedantic)

# -----------------------------------------------------------------------------
# Eigen: use system installation if available, otherwise fetch from GitLab.
# -----------------------------------------------------------------------------
find_package(Eigen3 3.4 CONFIG QUIET)
if(NOT Eigen3_FOUND)
	message(STATUS "Eigen3 not found locally; fetching via FetchContent")
	include(FetchContent)
	FetchContent_Declare(
		Eigen3
		GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
		GIT_TAG        3.4.0
	)
	set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
	set(EIGEN_BUILD_TESTING OFF CACHE BOOL "" FORCE)
	set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
	set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)
	FetchContent_MakeAvailable(Eigen3)
endif()

# -----------------------------------------------------------------------------
# nlohmann/json: header-only.
#
# Strategy:
#   1. system install (find_package);
#   2. otherwise, download the headers-only release zip (~700 KB, no git
#      history) and synthesize an INTERFACE target that exports them. This is
#      orders of magnitude smaller / faster than a full git clone of the
#      repository, which is several hundred MB.
# -----------------------------------------------------------------------------
find_package(nlohmann_json 3.10 CONFIG QUIET)
if(NOT nlohmann_json_FOUND)
	message(STATUS "nlohmann_json not found locally; fetching release zip via FetchContent")
	include(FetchContent)
	FetchContent_Declare(
		nlohmann_json_headers
		URL      https://github.com/nlohmann/json/releases/download/v3.11.3/include.zip
		URL_HASH SHA256=a22461d13119ac5c78f205d3df1db13403e58ce1bb1794edc9313677313f4a9d
	)
	FetchContent_MakeAvailable(nlohmann_json_headers)

	add_library(nlohmann_json INTERFACE)
	add_library(nlohmann_json::nlohmann_json ALIAS nlohmann_json)
	target_include_directories(nlohmann_json INTERFACE
		${nlohmann_json_headers_SOURCE_DIR}/include)
endif()

# -----------------------------------------------------------------------------
# MCT material model library (optional) — pointed directly at the MCT source
# repo.
#
# We pick up headers from the live MCT repo (no copying) and link against its
# pre-built libmaterialModels.so. After editing any MCT source, the workflow is:
#
#   cd ${MCT_REPO_PATH} && cmake --build build
#
# and then rebuild FEM normally — CMake's include-dependency tracking picks up
# header changes in the MCT source automatically and recompiles the affected
# FEM .cpp files.
#
# Override the path with -DMCT_REPO_PATH=/path/to/models-constructor when the
# repo lives elsewhere (CI, other developer machines, etc.).
#
# FEM_WITH_MCT selects whether MCT is used:
#   AUTO (default) — use MCT if it is found at MCT_REPO_PATH, otherwise build
#                    without it;
#   ON             — require MCT (configure fails if it is missing);
#   OFF            — never use MCT.
# Without MCT the solver is fully functional with the built-in materials
# (neo_hookean, plus any user-written MaterialModel subclass); only the
# "mct" material type in the JSON config becomes unavailable.
#
# The FEM solver only touches MCT through src/material/mct_adapter.{h,cpp},
# which calls the explicit-friendly entry points feaInterfaceExplicit (commit)
# and feaInterfaceProbe (read-only) — never the CTO-bearing feaInterface.
# -----------------------------------------------------------------------------
set(FEM_WITH_MCT AUTO CACHE STRING "Use the MCT material library: AUTO, ON or OFF")
set_property(CACHE FEM_WITH_MCT PROPERTY STRINGS AUTO ON OFF)

set(MCT_REPO_PATH "$ENV{HOME}/my_programs/nsu_matmodel_repo/models-constructor"
	CACHE PATH "Path to the MCT (models-constructor) source repo")

set(MCT_FOUND FALSE)
if(EXISTS "${MCT_REPO_PATH}/build/libmaterialModels.so"
		AND EXISTS "${MCT_REPO_PATH}/src/fea_models/model_wrapper.h")
	set(MCT_FOUND TRUE)
endif()

if(FEM_WITH_MCT STREQUAL "ON" AND NOT MCT_FOUND)
	message(FATAL_ERROR
		"FEM_WITH_MCT=ON but MCT was not found at ${MCT_REPO_PATH} "
		"(need build/libmaterialModels.so and src/fea_models/model_wrapper.h). "
		"Build MCT first: cd ${MCT_REPO_PATH} && cmake --build build, "
		"override the location with -DMCT_REPO_PATH=/path/to/repo, "
		"or configure with -DFEM_WITH_MCT=OFF.")
endif()

set(FEM_USE_MCT FALSE)
if(MCT_FOUND AND NOT FEM_WITH_MCT STREQUAL "OFF")
	set(FEM_USE_MCT TRUE)
endif()

if(FEM_USE_MCT)
	message(STATUS "MCT material library: enabled (${MCT_REPO_PATH})")
	add_library(mct_models SHARED IMPORTED)
	set_target_properties(mct_models PROPERTIES
		IMPORTED_LOCATION ${MCT_REPO_PATH}/build/libmaterialModels.so
		INTERFACE_INCLUDE_DIRECTORIES ${MCT_REPO_PATH}/src
	)
else()
	message(STATUS "MCT material library: disabled — building with built-in materials only")
endif()

# -----------------------------------------------------------------------------
# Core library with all solver code.
# -----------------------------------------------------------------------------
add_library(fem_core STATIC
	src/material/neo_hookean.cpp
	src/material/crystal_plasticity.cpp
	src/material/material_orientation.cpp
	src/quadrature/quadrature_rules.cpp
	src/element/quad4.cpp
	src/element/hex8.cpp
	src/element/tri3.cpp
	src/element/tet4.cpp
	src/surface/line2_surface.cpp
	src/surface/line2_surface_axisym.cpp
	src/surface/quad4_surface.cpp
	src/surface/tri3_surface.cpp
	src/mesh/mesh.cpp
	src/assembler/serial_assembler.cpp
	src/solver/explicit_cd.cpp
	src/solver/stability.cpp
	src/io/loading_check.cpp
	src/io/vtk_writer.cpp
	src/io/output_fields_standard.cpp
	src/io/time_probe.cpp
	src/io/time_series_recorder.cpp
	src/io/bc_json.cpp
	src/io/gmsh_reader.cpp
	src/io/json/config.cpp
	src/bc/amplitude_curve.cpp
	src/bc/boundary_spec.cpp
	src/bc/compile_bcs.cpp
)

target_include_directories(fem_core PUBLIC ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(fem_core PUBLIC Eigen3::Eigen nlohmann_json::nlohmann_json)

if(FEM_USE_MCT)
	target_sources(fem_core PRIVATE src/material/mct_adapter.cpp)
	target_link_libraries(fem_core PUBLIC mct_models)
	target_compile_definitions(fem_core PUBLIC FEM_HAVE_MCT)
endif()

# -----------------------------------------------------------------------------
# fem_run — single-file CLI driver. Reads a JSON config and runs the solver.
# -----------------------------------------------------------------------------
add_executable(fem_run apps/fem_run.cpp)
target_link_libraries(fem_run PRIVATE fem_core)

# -----------------------------------------------------------------------------
# Tests.
# -----------------------------------------------------------------------------
enable_testing()

add_executable(test_generated_mesh tests/test_generated_mesh.cpp)
target_link_libraries(test_generated_mesh PRIVATE fem_core)
add_test(NAME test_generated_mesh COMMAND test_generated_mesh
	${CMAKE_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/tests/fixtures)

find_package(Python3 3.8 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
	add_test(NAME test_stability COMMAND ${Python3_EXECUTABLE}
		${CMAKE_SOURCE_DIR}/tests/test_stability.py $<TARGET_FILE:fem_run> ${CMAKE_SOURCE_DIR})
	add_test(NAME test_time_steps COMMAND ${Python3_EXECUTABLE}
		${CMAKE_SOURCE_DIR}/tests/test_time_steps.py $<TARGET_FILE:fem_run>
		${CMAKE_SOURCE_DIR}/examples/periodic_3d.json)
	add_test(NAME test_check_boundaries COMMAND ${Python3_EXECUTABLE}
		${CMAKE_SOURCE_DIR}/tests/test_check_boundaries.py $<TARGET_FILE:fem_run>
		${CMAKE_SOURCE_DIR}/examples/periodic_3d.json)
	add_test(NAME test_polycrystal_tools COMMAND ${Python3_EXECUTABLE}
		${CMAKE_SOURCE_DIR}/tests/test_polycrystal_tools.py ${CMAKE_SOURCE_DIR}
		$<TARGET_FILE:fem_run> $<TARGET_FILE:test_generated_mesh> ${CMAKE_CURRENT_BINARY_DIR})

	add_executable(test_polycrystal_3d tests/test_polycrystal_3d.cpp)
	target_link_libraries(test_polycrystal_3d PRIVATE fem_core)
	add_test(NAME test_polycrystal_3d COMMAND ${Python3_EXECUTABLE}
		${CMAKE_SOURCE_DIR}/tests/test_polycrystal_3d.py ${CMAKE_SOURCE_DIR}
		$<TARGET_FILE:test_polycrystal_3d> ${CMAKE_CURRENT_BINARY_DIR})
	set_tests_properties(test_polycrystal_3d PROPERTIES RUN_SERIAL TRUE)
endif()

add_executable(test_grain_orientation tests/test_grain_orientation.cpp)
target_link_libraries(test_grain_orientation PRIVATE fem_core)
add_test(NAME test_grain_orientation COMMAND test_grain_orientation
	${CMAKE_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR}/grain_orientation_test.json)

add_test(NAME test_material_groups COMMAND ${CMAKE_COMMAND}
	-DFEM_RUN=$<TARGET_FILE:fem_run> -DFIXTURES=${CMAKE_SOURCE_DIR}/tests/fixtures
	-DWORK=${CMAKE_CURRENT_BINARY_DIR}/material_groups_test
	-P ${CMAKE_SOURCE_DIR}/tests/test_material_groups.cmake)

add_executable(test_uniaxial_2d tests/test_uniaxial_2d.cpp)
target_link_libraries(test_uniaxial_2d PRIVATE fem_core)
add_test(NAME test_uniaxial_2d COMMAND test_uniaxial_2d)

add_executable(test_uniaxial_3d tests/test_uniaxial_3d.cpp)
target_link_libraries(test_uniaxial_3d PRIVATE fem_core)
add_test(NAME test_uniaxial_3d COMMAND test_uniaxial_3d)

add_executable(test_simplex tests/test_simplex.cpp)
target_link_libraries(test_simplex PRIVATE fem_core)
add_test(NAME test_simplex COMMAND test_simplex)

add_executable(test_periodic_plane_strain tests/test_periodic_plane_strain.cpp)
target_link_libraries(test_periodic_plane_strain PRIVATE fem_core)
add_test(NAME test_periodic_plane_strain COMMAND test_periodic_plane_strain)

add_executable(test_quadrature tests/test_quadrature.cpp)
target_link_libraries(test_quadrature PRIVATE fem_core)
add_test(NAME test_quadrature COMMAND test_quadrature)

add_executable(test_tensors tests/test_tensors.cpp)
target_link_libraries(test_tensors PRIVATE fem_core)
add_test(NAME test_tensors COMMAND test_tensors)

add_executable(test_crystal_plasticity tests/test_crystal_plasticity.cpp)
target_link_libraries(test_crystal_plasticity PRIVATE fem_core)
add_test(NAME test_crystal_plasticity COMMAND test_crystal_plasticity
	${CMAKE_SOURCE_DIR}/tests/fixtures/crystal_plasticity)

add_executable(test_crystal_plasticity_config tests/test_crystal_plasticity_config.cpp)
target_link_libraries(test_crystal_plasticity_config PRIVATE fem_core)
add_test(NAME test_crystal_plasticity_config COMMAND test_crystal_plasticity_config
	${CMAKE_SOURCE_DIR}/examples/crystal_plasticity_single/shear.json
	${CMAKE_CURRENT_BINARY_DIR}/crystal_plasticity_config_test.json)

add_executable(test_uniaxial_multi_2d tests/test_uniaxial_multi_2d.cpp)
target_link_libraries(test_uniaxial_multi_2d PRIVATE fem_core)
add_test(NAME test_uniaxial_multi_2d COMMAND test_uniaxial_multi_2d)

add_executable(test_uniaxial_multi_3d tests/test_uniaxial_multi_3d.cpp)
target_link_libraries(test_uniaxial_multi_3d PRIVATE fem_core)
add_test(NAME test_uniaxial_multi_3d COMMAND test_uniaxial_multi_3d)

add_executable(test_hourglass tests/test_hourglass.cpp)
target_link_libraries(test_hourglass PRIVATE fem_core)
add_test(NAME test_hourglass COMMAND test_hourglass)

add_executable(test_element_equilibrium tests/test_element_equilibrium.cpp)
target_link_libraries(test_element_equilibrium PRIVATE fem_core)
add_test(NAME test_element_equilibrium COMMAND test_element_equilibrium)

add_executable(test_patch_2d tests/test_patch_2d.cpp)
target_link_libraries(test_patch_2d PRIVATE fem_core)
add_test(NAME test_patch_2d COMMAND test_patch_2d)

add_executable(test_patch_3d tests/test_patch_3d.cpp)
target_link_libraries(test_patch_3d PRIVATE fem_core)
add_test(NAME test_patch_3d COMMAND test_patch_3d)

add_executable(test_planestress_2d tests/test_planestress_2d.cpp)
target_link_libraries(test_planestress_2d PRIVATE fem_core)
add_test(NAME test_planestress_2d COMMAND test_planestress_2d)

add_executable(test_axisymmetric_patch tests/test_axisymmetric_patch.cpp)
target_link_libraries(test_axisymmetric_patch PRIVATE fem_core)
add_test(NAME test_axisymmetric_patch COMMAND test_axisymmetric_patch)

add_executable(test_reaction_probe tests/test_reaction_probe.cpp)
target_link_libraries(test_reaction_probe PRIVATE fem_core)
add_test(NAME test_reaction_probe COMMAND test_reaction_probe)

add_executable(test_damping tests/test_damping.cpp)
target_link_libraries(test_damping PRIVATE fem_core)
add_test(NAME test_damping COMMAND test_damping)

add_executable(test_anisotropic_orientation tests/test_anisotropic_orientation.cpp)
target_link_libraries(test_anisotropic_orientation PRIVATE fem_core)
add_test(NAME test_anisotropic_orientation COMMAND test_anisotropic_orientation)

# Beam-bending suite (Iter 2, phase 2H): full-integration baseline plus
# reduced-integration runs with and without Ganzenmueller stabilization.
# Split into 2D (Quad4, plane strain) and 3D (Hex8) subfolders.
add_executable(test_beam_full_integration tests/beam_bending/2d/test_beam_full_integration.cpp)
target_link_libraries(test_beam_full_integration PRIVATE fem_core)
add_test(NAME test_beam_full_integration COMMAND test_beam_full_integration)

add_executable(test_beam_reduced_no_stab tests/beam_bending/2d/test_beam_reduced_no_stab.cpp)
target_link_libraries(test_beam_reduced_no_stab PRIVATE fem_core)
add_test(NAME test_beam_reduced_no_stab COMMAND test_beam_reduced_no_stab)

add_executable(test_beam_reduced_with_stab tests/beam_bending/2d/test_beam_reduced_with_stab.cpp)
target_link_libraries(test_beam_reduced_with_stab PRIVATE fem_core)
add_test(NAME test_beam_reduced_with_stab COMMAND test_beam_reduced_with_stab)

# Diagnostic sweep (not a ctest): prints tip-reaction vs Ny table.
add_executable(sweep_ny tests/beam_bending/2d/sweep_ny.cpp)
target_link_libraries(sweep_ny PRIVATE fem_core)

# 3D analogue (Hex8 + edge load across the thickness).
add_executable(test_beam_full_integration_3d tests/beam_bending/3d/test_beam_full_integration.cpp)
target_link_libraries(test_beam_full_integration_3d PRIVATE fem_core)
add_test(NAME test_beam_full_integration_3d COMMAND test_beam_full_integration_3d)

add_executable(test_beam_reduced_no_stab_3d tests/beam_bending/3d/test_beam_reduced_no_stab.cpp)
target_link_libraries(test_beam_reduced_no_stab_3d PRIVATE fem_core)
add_test(NAME test_beam_reduced_no_stab_3d COMMAND test_beam_reduced_no_stab_3d)

add_executable(test_beam_reduced_with_stab_3d tests/beam_bending/3d/test_beam_reduced_with_stab.cpp)
target_link_libraries(test_beam_reduced_with_stab_3d PRIVATE fem_core)
add_test(NAME test_beam_reduced_with_stab_3d COMMAND test_beam_reduced_with_stab_3d)

# Boundary-condition pipeline (Iter 3 prep): amplitude curves, JSON parser,
# spec-driven Dirichlet path through ExplicitCDSolver.
add_executable(test_amplitude_curve tests/test_amplitude_curve.cpp)
target_link_libraries(test_amplitude_curve PRIVATE fem_core)
add_test(NAME test_amplitude_curve COMMAND test_amplitude_curve)

add_executable(test_bc_json tests/test_bc_json.cpp)
target_link_libraries(test_bc_json PRIVATE fem_core)
add_test(NAME test_bc_json COMMAND test_bc_json)

add_executable(test_dirichlet_via_spec tests/test_dirichlet_via_spec.cpp)
target_link_libraries(test_dirichlet_via_spec PRIVATE fem_core)
add_test(NAME test_dirichlet_via_spec COMMAND test_dirichlet_via_spec)

add_executable(test_gmsh_reader tests/test_gmsh_reader.cpp)
target_link_libraries(test_gmsh_reader PRIVATE fem_core)
add_test(NAME test_gmsh_reader
	COMMAND test_gmsh_reader
	WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

add_executable(test_multi_material_2d tests/test_multi_material_2d.cpp)
target_link_libraries(test_multi_material_2d PRIVATE fem_core)
add_test(NAME test_multi_material_2d
	COMMAND test_multi_material_2d
	WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# Iter 3 — pressure boundary conditions: surface element family.
add_executable(test_line2_surface tests/test_line2_surface.cpp)
target_link_libraries(test_line2_surface PRIVATE fem_core)
add_test(NAME test_line2_surface COMMAND test_line2_surface)

add_executable(test_quad4_surface tests/test_quad4_surface.cpp)
target_link_libraries(test_quad4_surface PRIVATE fem_core)
add_test(NAME test_quad4_surface COMMAND test_quad4_surface)

add_executable(test_face_tables tests/test_face_tables.cpp)
target_link_libraries(test_face_tables PRIVATE fem_core)
add_test(NAME test_face_tables COMMAND test_face_tables)

add_executable(test_pressure_quad4_face tests/test_pressure_quad4_face.cpp)
target_link_libraries(test_pressure_quad4_face PRIVATE fem_core)
add_test(NAME test_pressure_quad4_face COMMAND test_pressure_quad4_face)

add_executable(test_pressure_hex8_face tests/test_pressure_hex8_face.cpp)
target_link_libraries(test_pressure_hex8_face PRIVATE fem_core)
add_test(NAME test_pressure_hex8_face COMMAND test_pressure_hex8_face)

add_executable(test_pressure_follower tests/test_pressure_follower.cpp)
target_link_libraries(test_pressure_follower PRIVATE fem_core)
add_test(NAME test_pressure_follower COMMAND test_pressure_follower)

add_executable(test_cylinder_inflation_axisym tests/test_cylinder_inflation_axisym.cpp)
target_link_libraries(test_cylinder_inflation_axisym PRIVATE fem_core)
add_test(NAME test_cylinder_inflation_axisym COMMAND test_cylinder_inflation_axisym)
