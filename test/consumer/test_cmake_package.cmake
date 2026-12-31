# CTest test "cmake_package": installs libsdpb (component Development) to a temporary prefix,
# builds test/consumer against it with find_package(SDPB) and runs it: the SDPs of pmp_to_sdp and
# pmp_source (on 1 and 3 processes) must be the same as the one that pmp2sdp writes, and solve_sdp
# (on 1 and 3 processes) must find the solution. Removes the prefix (about 200 MB) if the test
# passes.
# First, find_package(SDPB) must reject a FLINT of another major.minor version (999.0) and a
# Boost of another release that the project found before (test/consumer/not_found).
#   cmake -DBUILD_DIR=<SDPB build> -DSOURCE_DIR=<SDPB source> -DMPIRUN=<launcher>
#         -DPMP2SDP=<pmp2sdp program> [-DCONFIG=<build configuration>]
#         [-DCXX_COMPILER=<compiler>] -P test_cmake_package.cmake
# The consumer gets only the install's prefix, without the environment variables that are
# searched before it (CMAKE_PREFIX_PATH, PKG_CONFIG_PATH, <Package>_ROOT, ...):
# find_package(SDPB) finds the dependencies where the SDPB build found them.
set(work "${BUILD_DIR}/test/consumer")
file(REMOVE_RECURSE "${work}")

function(run)
  execute_process(COMMAND ${ARGN} RESULT_VARIABLE result)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Failed (${result}): ${ARGN}")
  endif()
endfunction()

set(config "")
if(CONFIG)
  set(config --config "${CONFIG}")
endif()
run("${CMAKE_COMMAND}" --install "${BUILD_DIR}" ${config} --prefix "${work}/install"
  --component Development)
# Environment variables that find_package and SDPB's find modules search before the recorded
# prefixes (PKG_CONFIG_PATH: their pkg-config hints)
foreach(variable CMAKE_PREFIX_PATH CMAKE_INCLUDE_PATH CMAKE_LIBRARY_PATH PKG_CONFIG_PATH MPI_HOME)
  unset(ENV{${variable}})
endforeach()
foreach(package MPI Boost GMP MPFR Elemental LibXml2 RapidJSON LibArchive FLINT CBLAS)
  string(TOUPPER "${package}" upper)
  unset(ENV{${package}_ROOT})
  unset(ENV{${upper}_ROOT})
endforeach()
set(options "")
if(CXX_COMPILER)
  list(APPEND options "-DCMAKE_CXX_COMPILER=${CXX_COMPILER}")
endif()
file(WRITE "${work}/other_flint/include/flint/flint.h"
  "#define __FLINT_VERSION 999\n#define __FLINT_VERSION_MINOR 0\n#define __FLINT_VERSION_PATCHLEVEL 0\n")
file(WRITE "${work}/other_flint/lib/libflint.so" "")
file(WRITE "${work}/other_boost/boost/version.hpp" "#define BOOST_VERSION 100000\n")
run("${CMAKE_COMMAND}" -S "${SOURCE_DIR}/test/consumer/not_found" -B "${work}/not_found_flint"
  "-DCMAKE_PREFIX_PATH=${work}/install" ${options} "-DFLINT_ROOT=${work}/other_flint"
  "-DEXPECTED=^SDPB needs FLINT,")
run("${CMAKE_COMMAND}" -S "${SOURCE_DIR}/test/consumer/not_found" -B "${work}/not_found_boost"
  "-DCMAKE_PREFIX_PATH=${work}/install" ${options} "-DOTHER_BOOST_INCLUDE=${work}/other_boost"
  "-DEXPECTED=found Boost 1\\.0\\.0 ")
run("${CMAKE_COMMAND}" -S "${SOURCE_DIR}/test/consumer" -B "${work}/build"
  "-DCMAKE_PREFIX_PATH=${work}/install" ${options})
# Each compile of the header checks takes about 0.5 GB
run("${CMAKE_COMMAND}" --build "${work}/build" --parallel 4)
separate_arguments(mpirun UNIX_COMMAND "${MPIRUN}")
run("${CMAKE_COMMAND}" -E chdir "${work}/build" ${mpirun} -n 1 "${work}/build/converter_example")
if(NOT EXISTS "${work}/build/sdp/block_data_2.bin")
  message(FATAL_ERROR "The converter example did not write all three blocks")
endif()
run(${mpirun} -n 1 "${PMP2SDP}" -i "${SOURCE_DIR}/test/data/end-to-end_tests/1d/input/pmp.json"
  -o "${work}/reference" -p 128 -f json -v 0)
run(${mpirun} -n 1 "${work}/build/pmp_to_sdp" "${work}/sdp" "${work}/reference")
foreach(processes 1 3)
  run(${mpirun} -n ${processes} "${work}/build/pmp_source" --work "${work}/source_${processes}"
    -o "${work}/source_${processes}/sdp" -p 128 -f json -v 0 --reference "${work}/reference")
  run(${mpirun} -n ${processes} "${work}/build/solve_sdp")
endforeach()
file(REMOVE_RECURSE "${work}")
