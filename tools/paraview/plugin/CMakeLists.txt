set(CMAKE_AUTOMOC ON)
paraview_plugin_add_dock_window(
    CLASS_NAME FemWorkbenchDock DOCK_AREA Right
    INTERFACES fem_interface SOURCES fem_sources)

paraview_add_plugin(FemWorkbench
    VERSION "0.1"
    REQUIRED_ON_CLIENT
    UI_INTERFACES ${fem_interface}
    SOURCES ${fem_sources} FemWorkbenchDock.cxx FemWorkbenchDock.h)

get_filename_component(fem_project_root "${CMAKE_CURRENT_SOURCE_DIR}/../../.." ABSOLUTE)
target_compile_features(FemWorkbench PRIVATE cxx_std_17)
target_compile_definitions(FemWorkbench PRIVATE
    FEM_PROJECT_ROOT="${fem_project_root}"
    FEM_UV_EXECUTABLE="${FEM_UV_EXECUTABLE}")
target_link_libraries(FemWorkbench PRIVATE
    ParaView::pqApplicationComponents ParaView::pqComponents
    ParaView::RemotingViews VTK::RenderingCore)
