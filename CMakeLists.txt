cmake_minimum_required(VERSION 3.21)
project(SDPB LANGUAGES CXX)

if(PROJECT_SOURCE_DIR STREQUAL PROJECT_BINARY_DIR)
  message(FATAL_ERROR "In-source builds are not supported. Use a build directory, e.g. 'cmake -B build'.")
endif()
if(EXISTS "${PROJECT_BINARY_DIR}/c4che")
  message(FATAL_ERROR "${PROJECT_BINARY_DIR} contains a waf build. Remove it or use another build directory.")
endif()

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake")

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type: Release, Debug, RelWithDebInfo or MinSizeRel" FORCE)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# All executables go to the build directory, e.g. build/sdpb
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
# Installed executables find dependencies outside system directories
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)

# Dependencies

# SDPB does not use the deprecated MPI C++ bindings
set(MPI_CXX_SKIP_MPICXX ON)
find_package(MPI REQUIRED COMPONENTS CXX)
find_package(Boost 1.70 REQUIRED CONFIG
  COMPONENTS date_time filesystem iostreams program_options serialization
  OPTIONAL_COMPONENTS stacktrace_backtrace stacktrace_addr2line stacktrace_basic)
# Boost.Process, used by integration tests, is a compiled library since Boost 1.89
if(Boost_VERSION VERSION_GREATER_EQUAL 1.89)
  find_package(Boost REQUIRED CONFIG COMPONENTS process)
endif()
find_package(GMP REQUIRED)
find_package(MPFR REQUIRED)
find_package(Elemental REQUIRED)
find_package(LibXml2 REQUIRED)
find_package(RapidJSON REQUIRED)
find_package(LibArchive REQUIRED)
find_package(FLINT 2.8 REQUIRED)
find_package(CBLAS REQUIRED)
find_package(TBB 2021 REQUIRED CONFIG)
find_package(MPSolve 3.2.2 REQUIRED)

# Boost.Stacktrace prints source locations only with a backend library.
# Use the first backend that links, otherwise header-only.
include(CheckCXXSourceCompiles)
# Check results are cached, repeat the checks if Boost changes
if(NOT Boost_DIR STREQUAL "${_SDPB_STACKTRACE_CHECKED_BOOST_DIR}")
  foreach(backend IN ITEMS backtrace addr2line basic)
    unset(SDPB_BOOST_STACKTRACE_${backend}_LINKS CACHE)
  endforeach()
  set(_SDPB_STACKTRACE_CHECKED_BOOST_DIR "${Boost_DIR}" CACHE INTERNAL "")
endif()
set(stacktrace_backend ${CMAKE_DL_LIBS})
set(stacktrace_define "")
foreach(backend IN ITEMS backtrace addr2line basic)
  if(NOT Boost_stacktrace_${backend}_FOUND)
    continue()
  endif()
  set(CMAKE_REQUIRED_LIBRARIES Boost::stacktrace_${backend} ${CMAKE_DL_LIBS})
  set(CMAKE_REQUIRED_DEFINITIONS -DBOOST_STACKTRACE_LINK)
  check_cxx_source_compiles([[
#include <boost/stacktrace.hpp>
int main() { boost::stacktrace::stacktrace(); }
]] SDPB_BOOST_STACKTRACE_${backend}_LINKS)
  unset(CMAKE_REQUIRED_LIBRARIES)
  unset(CMAKE_REQUIRED_DEFINITIONS)
  if(SDPB_BOOST_STACKTRACE_${backend}_LINKS)
    set(stacktrace_backend Boost::stacktrace_${backend} ${CMAKE_DL_LIBS})
    set(stacktrace_define BOOST_STACKTRACE_LINK)
    break()
  endif()
endforeach()
message(STATUS "Boost.Stacktrace backend: ${stacktrace_backend}")

# External dependencies of all SDPB targets except MPSolve.
# Include directories are searched in this order.
set(SDPB_DEPENDENCIES
  MPI::MPI_CXX
  GMP::gmpxx
  MPFR::MPFR
  Boost::headers Boost::date_time Boost::filesystem Boost::iostreams Boost::program_options Boost::serialization
  ${stacktrace_backend}
  Elemental::El
  LibXml2::LibXml2
  RapidJSON::RapidJSON
  LibArchive::LibArchive
  FLINT::FLINT
  CBLAS::CBLAS
  TBB::tbb)

include(CheckPackageVersions)
sdpb_check_package_versions(${SDPB_DEPENDENCIES} MPSolve::MPSolve)

# Generates sdpb/sdpb_version.hxx at every build
set(SDPB_VERSION_STRING "" CACHE STRING "SDPB version, e.g. 3.1.0. Empty: run 'git describe' at every build")
find_package(Git QUIET)
set(generated_dir "${PROJECT_BINARY_DIR}/generated")
add_custom_target(sdpb_version
  COMMAND "${CMAKE_COMMAND}" "-DVERSION=${SDPB_VERSION_STRING}"
    -DSOURCE_DIR=${PROJECT_SOURCE_DIR} -DGIT_EXECUTABLE=${GIT_EXECUTABLE}
    -DOUTPUT=${generated_dir}/sdpb/sdpb_version.hxx -DPACKAGE_OUTPUT=${generated_dir}/SDPBBuildVersion.cmake
    -P ${PROJECT_SOURCE_DIR}/cmake/SdpbVersion.cmake
  BYPRODUCTS "${generated_dir}/sdpb/sdpb_version.hxx" "${generated_dir}/SDPBBuildVersion.cmake"
  VERBATIM)

# Build settings of SDPB's own targets, not passed to users of the installed library. Defines that
# change what the installed headers declare go on sdpb_lib PUBLIC instead.
add_library(sdpb_options INTERFACE)
add_dependencies(sdpb_options sdpb_version)
target_include_directories(sdpb_options INTERFACE "${generated_dir}")
# -g1: stack traces show source locations. All debug information is read for some functions of a stack trace, which
# takes seconds if there is much of it. So -g is only for the build types Debug and RelWithDebInfo, and the matrix
# kernels, which are compiled for many numbers of words, have none. Their errors name the file and line anyway.
# -UNDEBUG: keep assert() enabled in dependency headers, e.g. RapidJSON, as in waf builds.
target_compile_options(sdpb_options INTERFACE -Wall -Wextra -Werror=return-type
  $<IF:$<OR:$<CONFIG:Debug>,$<CONFIG:RelWithDebInfo>>,-g,$<IF:$<BOOL:$<TARGET_PROPERTY:SDPB_NO_DEBUG_INFO>>,-g0,-g1>>
  -UNDEBUG)

# libsdpb: the library code under src/sdpb/; each directory adds its sources
add_library(sdpb_lib STATIC)
target_link_libraries(sdpb_lib PUBLIC ${SDPB_DEPENDENCIES} $<BUILD_INTERFACE:sdpb_options>)
# Static only for now: its interface may still change in any release.
# Position-independent code: users can also link libsdpb into shared libraries (e.g. Python modules)
set_target_properties(sdpb_lib PROPERTIES OUTPUT_NAME sdpb EXPORT_NAME sdpb POSITION_INDEPENDENT_CODE ON)
# The name that find_package(SDPB) gives it. A project that adds SDPB with add_subdirectory()
# would also get SDPB's build settings (sdpb_options): use the installed package instead.
add_library(SDPB::sdpb ALIAS sdpb_lib)
# Installed headers: each directory lists its own, see cmake/SdpbInstalledHeaders.cmake
include(SdpbInstalledHeaders)
target_compile_features(sdpb_lib PUBLIC cxx_std_17)
# sdpb/sdpb_util/assert.hxx includes Boost.Stacktrace: users compile it with the same settings
target_compile_definitions(sdpb_lib PUBLIC
  ${stacktrace_define}
  # Boost.Stacktrace requires it on macOS
  $<$<PLATFORM_ID:Darwin>:_GNU_SOURCE>)

add_subdirectory(src/sdpb/sdpb_util)
add_subdirectory(src/sdpb/sdpb_elemental)
add_subdirectory(src/sdpb/matrix)
add_subdirectory(src/sdpb/pmp)
add_subdirectory(src/sdpb/pmp2sdp)
add_subdirectory(src/sdpb/pmp_read)
add_subdirectory(src/sdpb/sdp_solve)
add_subdirectory(src/sdpb/sdpa_solve)
add_subdirectory(src/sdpb/solve)
add_subdirectory(apps)

include(GNUInstallDirs)
install(TARGETS sdpb ope_oracle approx_objective pmp2sdp pmp2functions spectrum)

# Library, headers and CMake package: find_package(SDPB), target SDPB::sdpb.
# Install component Development (cmake --install <build> --component Development).
option(SDPB_INSTALL_LIBRARY "Install libsdpb, its headers and its CMake package" ON)
if(SDPB_INSTALL_LIBRARY)
  set(package_dir "${CMAKE_INSTALL_LIBDIR}/cmake/SDPB")
  # Each target that sdpb_lib links must be exported too, e.g. a GPU part. ($<BUILD_INTERFACE:...>
  # suits only targets without code, such as sdpb_options.)
  sdpb_install_library(SDPBTargets Development)
  install(EXPORT SDPBTargets NAMESPACE SDPB:: DESTINATION "${package_dir}" COMPONENT Development)
  include(CMakePackageConfigHelpers)
  # find_package(SDPB) searches each dependency also where it was found for libsdpb: in the
  # prefix of a file that the build found, the part of its path before the last lib*/,
  # include/ or bin/ directory (e.g. /usr for /usr/lib/x86_64-linux-gnu/libgmp.so)
  function(sdpb_prefix_of out path)
    set(prefix "")
    if(path MATCHES "^(.*)/(lib|lib32|lib64|libx32|include|bin)(/.*)?$")
      set(prefix "${CMAKE_MATCH_1}")
    endif()
    set(${out} "${prefix}" PARENT_SCOPE)
  endfunction()
  sdpb_prefix_of(prefix_MPI "${MPI_CXX_COMPILER}")
  sdpb_prefix_of(prefix_Boost "${Boost_DIR}")
  sdpb_prefix_of(prefix_GMP "${GMP_LIBRARY}")
  sdpb_prefix_of(prefix_MPFR "${MPFR_LIBRARY}")
  sdpb_prefix_of(prefix_Elemental "${Elemental_LIBRARY}")
  sdpb_prefix_of(prefix_LibXml2 "${LIBXML2_LIBRARY}")
  sdpb_prefix_of(prefix_RapidJSON "${RapidJSON_INCLUDE_DIR}")
  sdpb_prefix_of(prefix_LibArchive "${LibArchive_LIBRARY}")
  sdpb_prefix_of(prefix_FLINT "${FLINT_LIBRARY}")
  sdpb_prefix_of(prefix_TBB "${TBB_DIR}")
  sdpb_prefix_of(prefix_CBLAS "${CBLAS_LIBRARY}")
  # find_package(SDPB) requires the Boost release that libsdpb was built with (Boost's libraries
  # don't keep their ABI between releases), and FLINT of the same major.minor version (its
  # soname changes with each minor release)
  math(EXPR boost_version_macro
    "${Boost_VERSION_MAJOR} * 100000 + ${Boost_VERSION_MINOR} * 100 + ${Boost_VERSION_PATCH}")
  string(REGEX MATCH "^([0-9]+)\\.([0-9]+)" flint_major_minor "${FLINT_VERSION}")
  math(EXPR flint_next_minor "${CMAKE_MATCH_2} + 1")
  set(flint_version_range "${flint_major_minor}...<${CMAKE_MATCH_1}.${flint_next_minor}")
  # FindCBLAS finds only OpenBLAS by itself: find_package(SDPB) presets another BLAS
  set(other_cblas_library "")
  set(other_cblas_include_dir "")
  get_filename_component(cblas_name "${CBLAS_LIBRARY}" NAME)
  if(NOT cblas_name MATCHES "^(lib)?openblas\\.(a|so|dylib|lib)$")
    set(other_cblas_library "${CBLAS_LIBRARY}")
    set(other_cblas_include_dir "${CBLAS_INCLUDE_DIR}")
  endif()
  set(stacktrace_component "")
  if(stacktrace_define)
    string(REPLACE "Boost::" "" stacktrace_component "${stacktrace_backend}")
    if(CMAKE_DL_LIBS)
      list(REMOVE_ITEM stacktrace_component ${CMAKE_DL_LIBS})
    endif()
  endif()
  configure_package_config_file(cmake/SDPBConfig.cmake.in "${PROJECT_BINARY_DIR}/SDPBConfig.cmake"
    INSTALL_DESTINATION "${package_dir}")
  install(FILES
    "${PROJECT_BINARY_DIR}/SDPBConfig.cmake"
    # SDPB_VERSION after find_package(SDPB), for information: the version of the build, as in
    # sdpb_version.hxx. No SDPBConfigVersion.cmake while the interface may change in any
    # release: find_package(SDPB <version>) fails.
    "${generated_dir}/SDPBBuildVersion.cmake"
    cmake/FindCBLAS.cmake
    cmake/FindElemental.cmake
    cmake/FindFLINT.cmake
    cmake/FindGMP.cmake
    cmake/FindMPFR.cmake
    cmake/FindRapidJSON.cmake
    cmake/SdpbHeaderVersion.cmake
    DESTINATION "${package_dir}"
    COMPONENT Development)
endif()

enable_testing()
add_subdirectory(test)
