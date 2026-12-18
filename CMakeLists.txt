cmake_minimum_required(VERSION 3.16)
project(MedialHexMeshing LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(ENABLE_OPENMP "Enable OpenMP parallelization" ON)
option(USE_GUROBI "Use optional Gurobi ILP solver for conforming tessellation" OFF)
set(CINOLIB_DIR "" CACHE PATH "Optional local path to an existing cinolib checkout")

# --- CinoLib (MIT, header-only geometry & hex-mesh data structures) ---
if(CINOLIB_DIR AND EXISTS "${CINOLIB_DIR}/include/cinolib/meshes/hexmesh.h")
  message(STATUS "Using local CinoLib at: ${CINOLIB_DIR}")
  set(CINOLIB_INCLUDE_DIR "${CINOLIB_DIR}/include")
  set(CINOLIB_BUNDLED_EIGEN "${CINOLIB_DIR}/external/eigen")
else()
  include(FetchContent)
  FetchContent_Declare(
    cinolib
    GIT_REPOSITORY https://github.com/mlivesu/cinolib.git
    GIT_TAG master
    GIT_SHALLOW TRUE
  )
  FetchContent_Populate(cinolib)
  message(STATUS "Fetched CinoLib to: ${cinolib_SOURCE_DIR}")
  set(CINOLIB_INCLUDE_DIR "${cinolib_SOURCE_DIR}/include")
  set(CINOLIB_BUNDLED_EIGEN "${cinolib_SOURCE_DIR}/external/eigen")
endif()

# --- Eigen3 (prefer system Eigen3, fall back to cinolib's bundled Eigen) ---
find_package(Eigen3 3.3 QUIET NO_MODULE)

# --- OpenMP ---
if(ENABLE_OPENMP)
  if(APPLE)
    find_path(LIBOMP_INCLUDE_DIR omp.h
      HINTS /opt/homebrew/opt/libomp/include /usr/local/opt/libomp/include)
    find_library(LIBOMP_LIBRARY omp
      HINTS /opt/homebrew/opt/libomp/lib /usr/local/opt/libomp/lib)
    if(LIBOMP_INCLUDE_DIR AND LIBOMP_LIBRARY)
      set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp")
      set(OpenMP_CXX_LIB_NAMES "omp")
      set(OpenMP_omp_LIBRARY "${LIBOMP_LIBRARY}")
      set(OpenMP_CXX_INCLUDE_DIR "${LIBOMP_INCLUDE_DIR}")
    endif()
  endif()
  find_package(OpenMP)
endif()

# --- Optional Gurobi ILP Solver ---
set(ILP_INCLUDE_DIRS "")
set(ILP_LIBRARIES "")
set(ILP_COMPILE_DEFS "")
if(USE_GUROBI)
  find_path(GUROBI_INCLUDE_DIR gurobi_c++.h
    HINTS ENV GUROBI_HOME PATH_SUFFIXES include)
  find_library(GUROBI_CXX_LIB NAMES gurobi_c++ gurobi_c++md2019
    HINTS ENV GUROBI_HOME PATH_SUFFIXES lib)
  find_library(GUROBI_C_LIB NAMES gurobi110 gurobi100 gurobi95 gurobi91 gurobi
    HINTS ENV GUROBI_HOME PATH_SUFFIXES lib)
  if(GUROBI_INCLUDE_DIR AND GUROBI_CXX_LIB AND GUROBI_C_LIB)
    list(APPEND ILP_INCLUDE_DIRS ${GUROBI_INCLUDE_DIR})
    list(APPEND ILP_LIBRARIES ${GUROBI_CXX_LIB} ${GUROBI_C_LIB})
    list(APPEND ILP_COMPILE_DEFS USE_GUROBI)
    message(STATUS "Using Gurobi ILP solver")
  else()
    message(FATAL_ERROR "USE_GUROBI=ON but Gurobi was not found. Set GUROBI_HOME or turn USE_GUROBI=OFF.")
  endif()
endif()

# --- Core Library ---
add_library(medial_hex_core STATIC
  src/medial_mesh.cc
  src/domain_processor.cc
  src/face_skeleton_mesher.cc
  src/edge_subdivision.cc
  src/branch_processor.cc
  src/conforming_tessellation.cc
  src/volume_fitting_cvif.cc
  src/hex_mesh_optimizer.cc
)

target_include_directories(medial_hex_core PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/src
  ${CINOLIB_INCLUDE_DIR}
  ${ILP_INCLUDE_DIRS}
)

if(TARGET Eigen3::Eigen)
  target_link_libraries(medial_hex_core PUBLIC Eigen3::Eigen)
elseif(EXISTS "${CINOLIB_BUNDLED_EIGEN}/Eigen/Core")
  target_include_directories(medial_hex_core PUBLIC ${CINOLIB_BUNDLED_EIGEN})
else()
  message(FATAL_ERROR "Eigen3 was not found.")
endif()

target_compile_definitions(medial_hex_core PUBLIC ${ILP_COMPILE_DEFS})
target_link_libraries(medial_hex_core PUBLIC ${ILP_LIBRARIES})

if(OpenMP_CXX_FOUND)
  target_link_libraries(medial_hex_core PUBLIC OpenMP::OpenMP_CXX)
  if(APPLE AND LIBOMP_INCLUDE_DIR)
    target_include_directories(medial_hex_core PUBLIC ${LIBOMP_INCLUDE_DIR})
  endif()
endif()

if(MSVC)
  target_compile_definitions(medial_hex_core PUBLIC _USE_MATH_DEFINES NOMINMAX _CRT_SECURE_NO_WARNINGS)
endif()

# --- CLI Executable ---
add_executable(medial_hex_meshing src/main.cc)
target_link_libraries(medial_hex_meshing PRIVATE medial_hex_core)
