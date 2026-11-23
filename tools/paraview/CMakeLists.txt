cmake_minimum_required(VERSION 3.18)
project(FemWorkbench LANGUAGES C CXX)
include(GNUInstallDirs)
option(BUILD_SHARED_LIBS "Build the loadable ParaView plugin" ON)

find_package(ParaView 5.11 REQUIRED COMPONENTS pqApplicationComponents)
find_program(FEM_UV_EXECUTABLE uv REQUIRED)

# Some packaged VTK exports refer to system targets outside the selected components.
function(fem_find_vtk_dependency module target package)
    if(TARGET "VTK::${module}" AND NOT TARGET "${target}")
        get_target_property(dependencies "VTK::${module}" INTERFACE_LINK_LIBRARIES)
        if("${target}" IN_LIST dependencies)
            list(PREPEND CMAKE_MODULE_PATH "${ParaView_DIR}/vtk")
            find_package(${package} REQUIRED ${ARGN})
        endif()
    endif()
endfunction()

fem_find_vtk_dependency(libxml2 LibXml2::LibXml2 LibXml2)
fem_find_vtk_dependency(hdf5 hdf5::hdf5_hl HDF5 COMPONENTS C HL)
fem_find_vtk_dependency(vtkxdmfcore Boost::boost Boost)
fem_find_vtk_dependency(netcdf NetCDF::NetCDF NetCDF)

paraview_plugin_scan(
    PLUGIN_FILES "${CMAKE_CURRENT_SOURCE_DIR}/plugin/paraview.plugin"
    PROVIDES_PLUGINS fem_plugins
    ENABLE_BY_DEFAULT ON)
paraview_plugin_build(PLUGINS ${fem_plugins})
