cmake_minimum_required(VERSION 3.18)
project(IceFEM LANGUAGES C CXX)

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(ICEFEM_ENABLE_VTK "Build the optional interactive VTK visualization" OFF)
set(ICEFEM_LIBRARY_DIR "$ENV{LIBRARY_DIR}" CACHE PATH
  "Directory containing eigen, rapidjson, and HighFive source trees")

find_package(PkgConfig REQUIRED)
if(DEFINED ENV{PETSC_DIR})
  set(petsc_prefix "$ENV{PETSC_DIR}/$ENV{PETSC_ARCH}")
  set(ENV{PKG_CONFIG_PATH} "${petsc_prefix}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
  if(NOT HDF5_ROOT AND EXISTS "${petsc_prefix}/include/hdf5.h")
    set(HDF5_ROOT "${petsc_prefix}")
  endif()
endif()
pkg_search_module(PETSC REQUIRED IMPORTED_TARGET PETSc petsc)
set(HDF5_PREFER_PARALLEL TRUE)
find_package(HDF5 REQUIRED COMPONENTS C HL)
if(NOT HDF5_IS_PARALLEL)
  message(FATAL_ERROR "IceCode requires parallel HDF5. Set HDF5_ROOT to the parallel installation.")
endif()

find_path(EIGEN_INCLUDE_DIR Eigen/Core HINTS
  "${ICEFEM_LIBRARY_DIR}/eigen" PATH_SUFFIXES eigen3 REQUIRED)
find_path(RAPIDJSON_INCLUDE_DIR rapidjson/document.h HINTS
  "${ICEFEM_LIBRARY_DIR}/rapidjson/include" REQUIRED)
find_path(HIGHFIVE_INCLUDE_DIR highfive/H5File.hpp HINTS
  "${ICEFEM_LIBRARY_DIR}/HighFive/include" REQUIRED)

set(solver_sources main.cpp)
foreach(directory Initializations InputsOutputs Models Physics Solvers mesh utility)
  file(GLOB_RECURSE directory_sources CONFIGURE_DEPENDS "${directory}/*.cpp")
  list(APPEND solver_sources ${directory_sources})
endforeach()

add_executable(IceCode ${solver_sources})
target_compile_features(IceCode PRIVATE cxx_std_20)
target_include_directories(IceCode SYSTEM PRIVATE
  "${EIGEN_INCLUDE_DIR}" "${RAPIDJSON_INCLUDE_DIR}" "${HIGHFIVE_INCLUDE_DIR}"
  ${HDF5_INCLUDE_DIRS})
target_link_libraries(IceCode PRIVATE
  PkgConfig::PETSC ${HDF5_HL_LIBRARIES} ${HDF5_LIBRARIES})

if(ICEFEM_ENABLE_VTK)
  find_package(VTK REQUIRED COMPONENTS
    ChartsCore CommonColor CommonCore CommonDataModel CommonTransforms
    FiltersCore FiltersSources InteractionStyle RenderingAnnotation
    RenderingContext2D RenderingContextOpenGL2 RenderingCore RenderingFreeType
    RenderingGL2PSOpenGL2 RenderingOpenGL2 ViewsContext2D ViewsCore)
  target_compile_definitions(IceCode PRIVATE LOCALENVIRONMENT=1)
  target_link_libraries(IceCode PRIVATE ${VTK_LIBRARIES})
  vtk_module_autoinit(TARGETS IceCode MODULES ${VTK_LIBRARIES})
endif()
