cmake_minimum_required(VERSION 3.20)
project(stereotaxis VERSION 0.1.0 LANGUAGES C CXX)  # C: Debian/Ubuntu VTK config probes MPI_C

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()

if(MSVC)
  # /bigobj: ITK and Eigen templates overflow the default COFF section limit.
  # /permissive- and /Zc:__cplusplus: standard C++ behaviour, as on GCC/Clang.
  add_compile_options(/bigobj /permissive- /Zc:__cplusplus /utf-8)
  # NOMINMAX: keep <windows.h> (pulled in by VTK/ITK) from defining min/max macros.
  add_compile_definitions(NOMINMAX _USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS)
endif()

option(STX_BUILD_VIEWER "Build the VTK-based viewer (needs VTK 9)" ON)
option(STX_BUILD_TESTS "Build unit tests" ON)

# ---------------------------------------------------------------------------
# Dependencies
# ---------------------------------------------------------------------------
find_package(Eigen3 REQUIRED NO_MODULE)  # no version: vcpkg ships Eigen 5, whose config rejects "3.3"

# Only the ITK modules we actually use. Listing the IO modules here is what
# registers their readers/writers with ITK's factory system (via ITK_USE_FILE).
find_package(ITK 5 REQUIRED COMPONENTS
  ITKCommon
  ITKIOImageBase
  ITKIONIFTI
  ITKIONRRD
  ITKIOMeta
  ITKIOGDCM
  ITKGDCM          # GDCM itself: PET radiopharmaceutical tags (PetIO.cpp)
  ITKIOTransformBase
  ITKIOTransformInsightLegacy
  ITKImageGrid
  ITKMetricsv4
  ITKOptimizersv4
  ITKRegistrationMethodsv4
  ITKTransform
  ITKTransformFactory
  ITKDisplacementField
  ITKDistanceMap
)
include(${ITK_USE_FILE})

# ---------------------------------------------------------------------------
# Core library: math, volumes, coordinates, IO. No GUI dependencies.
# ---------------------------------------------------------------------------
add_library(stx_core
  src/core/Volume.cpp
  src/core/Stats.cpp
  src/core/Landmarks.cpp
  src/core/AcPc.cpp
  src/registration/PointRegistration.cpp
  src/registration/ImageRegistration.cpp
  src/registration/TemplateWarp.cpp
  src/atlas/Atlas.cpp
  src/core/Topology.cpp
  src/planning/Segmentation.cpp
  src/planning/Trajectory.cpp
  src/stimulation/Lead.cpp
  src/stimulation/FieldSolver.cpp
  src/stimulation/Axon.cpp
  src/io/ImageIO.cpp
  src/io/PetIO.cpp
)
add_library(stx::core ALIAS stx_core)
target_include_directories(stx_core PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
target_link_libraries(stx_core PUBLIC Eigen3::Eigen ${ITK_LIBRARIES})
# OpenMP (optional) parallelises the field solver's loops.
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
  target_link_libraries(stx_core PUBLIC OpenMP::OpenMP_CXX)
endif()
target_compile_options(stx_core PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra -Wpedantic>)

foreach(app stx-info stx-register stx-acpc stx-atlas stx-plan stx-stim stx-pet)
  add_executable(${app} apps/${app}.cpp)
  target_link_libraries(${app} PRIVATE stx::core)
endforeach()

# ---------------------------------------------------------------------------
# Viewer
# ---------------------------------------------------------------------------
if(STX_BUILD_VIEWER)
  find_package(VTK 9 REQUIRED COMPONENTS
    CommonCore
    CommonDataModel
    CommonTransforms
    FiltersCore
    FiltersSources
    IOImage
    InteractionStyle
    RenderingCore
    RenderingFreeType
    RenderingImage
    RenderingOpenGL2
  )
  add_executable(stx-viewer apps/stx-viewer.cpp)
  target_link_libraries(stx-viewer PRIVATE stx::core ${VTK_LIBRARIES})
  vtk_module_autoinit(TARGETS stx-viewer MODULES ${VTK_LIBRARIES})
endif()

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
if(STX_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
