# A project that uses an installed SDPB: find_package(SDPB), target SDPB::sdpb.
#   cmake -S test/consumer -B <dir> -DCMAKE_PREFIX_PATH=<SDPB prefix>
# Builds pmp_to_sdp, also as a shared library, pmp_source (a PMP input format of its own,
# converted by pmp2sdp()) and solve_sdp (an SDP in memory, solved by solve()), and compiles each
# installed header on its own.
cmake_minimum_required(VERSION 3.21)
project(sdpb_consumer LANGUAGES CXX)

# Library clients must build without Elemental installed.
set(CMAKE_DISABLE_FIND_PACKAGE_Elemental ON)
find_package(SDPB REQUIRED)

# Compile the converter exactly as printed, including its choice of environment.
set(guide "${CMAKE_CURRENT_SOURCE_DIR}/../../docs/Library.md")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${guide}")
file(READ "${guide}" text)
string(REGEX MATCH "```cpp\n(#include <sdpb/pmp2sdp/pmp2sdp.hxx>[^`]*)```" example "${text}")
if(NOT example)
  message(FATAL_ERROR "Missing converter example in ${guide}")
endif()
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/converter_example.cxx" "${CMAKE_MATCH_1}")
add_executable(converter_example "${CMAKE_CURRENT_BINARY_DIR}/converter_example.cxx")
target_link_libraries(converter_example PRIVATE SDPB::sdpb)

add_executable(pmp_to_sdp pmp_to_sdp.cxx)
target_link_libraries(pmp_to_sdp PRIVATE SDPB::sdpb)
add_executable(pmp_source pmp_source.cxx)
target_link_libraries(pmp_source PRIVATE SDPB::sdpb)
add_executable(solve_sdp solve_sdp.cxx)
target_link_libraries(solve_sdp PRIVATE SDPB::sdpb)
# libsdpb is position-independent code: it links into shared libraries too, all of it
add_library(pmp_to_sdp_shared SHARED pmp_to_sdp.cxx)
if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.24)
  target_link_libraries(pmp_to_sdp_shared PRIVATE "$<LINK_LIBRARY:WHOLE_ARCHIVE,SDPB::sdpb>")
else()
  # Only the objects that pmp_to_sdp needs
  target_link_libraries(pmp_to_sdp_shared PRIVATE SDPB::sdpb)
endif()

# Each installed header compiles on its own: it includes all it needs,
# and every header it includes is installed.
# The headers' directory: HEADER_DIRS of a file set (CMake 3.23 or later, for both SDPB's build and
# this project), else an include directory
set(include_dirs "")
foreach(property HEADER_DIRS INTERFACE_INCLUDE_DIRECTORIES)
  get_target_property(dirs SDPB::sdpb ${property})
  if(dirs)
    list(APPEND include_dirs ${dirs})
  endif()
endforeach()
set(headers "")
foreach(include_dir IN LISTS include_dirs)
  if(IS_DIRECTORY "${include_dir}/sdpb")
    file(GLOB_RECURSE headers RELATIVE "${include_dir}" "${include_dir}/sdpb/*.hxx")
    break()
  endif()
endforeach()
if(NOT headers)
  message(FATAL_ERROR "No headers in sdpb/ of the include directories of SDPB::sdpb: ${include_dirs}")
endif()
set(header_sources "")
foreach(header IN LISTS headers)
  string(MAKE_C_IDENTIFIER "${header}" name)
  set(source "${PROJECT_BINARY_DIR}/headers/${name}.cxx")
  file(CONFIGURE OUTPUT "${source}" CONTENT "#include <${header}>\n")
  list(APPEND header_sources "${source}")
endforeach()
add_library(installed_headers OBJECT ${header_sources})
target_link_libraries(installed_headers PRIVATE SDPB::sdpb)
