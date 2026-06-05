# Distributed under the OSI-approved BSD 3-Clause License.  See accompanying
# file Copyright.txt or https://cmake.org/licensing for details.

cmake_minimum_required(VERSION 3.5)

# If CMAKE_DISABLE_SOURCE_CHANGES is set to true and the source directory is an
# existing directory in our source tree, calling file(MAKE_DIRECTORY) on it
# would cause a fatal error, even though it would be a no-op.
if(NOT EXISTS "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-src")
  file(MAKE_DIRECTORY "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-src")
endif()
file(MAKE_DIRECTORY
  "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-build"
  "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-subbuild/nlohmann_json_headers-populate-prefix"
  "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-subbuild/nlohmann_json_headers-populate-prefix/tmp"
  "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-subbuild/nlohmann_json_headers-populate-prefix/src/nlohmann_json_headers-populate-stamp"
  "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-subbuild/nlohmann_json_headers-populate-prefix/src"
  "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-subbuild/nlohmann_json_headers-populate-prefix/src/nlohmann_json_headers-populate-stamp"
)

set(configSubDirs )
foreach(subDir IN LISTS configSubDirs)
    file(MAKE_DIRECTORY "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-subbuild/nlohmann_json_headers-populate-prefix/src/nlohmann_json_headers-populate-stamp/${subDir}")
endforeach()
if(cfgdir)
  file(MAKE_DIRECTORY "/home/otari/my_programs/cpp/FEM/build/_deps/nlohmann_json_headers-subbuild/nlohmann_json_headers-populate-prefix/src/nlohmann_json_headers-populate-stamp${cfgdir}") # cfgdir has leading slash
endif()
