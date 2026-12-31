add_library(catch2 STATIC "${PROJECT_SOURCE_DIR}/external/catch2/catch_amalgamated.cpp")
target_include_directories(catch2 PUBLIC "${PROJECT_SOURCE_DIR}/external")
target_compile_definitions(catch2 PUBLIC CATCH_AMALGAMATED_CUSTOM_MAIN)

add_executable(integration_tests
  src/integration_tests/main.cxx
  src/integration_tests/util/Float.cxx
  src/integration_tests/util/diff_functions_json.cxx
  src/integration_tests/util/diff_sdp.cxx
  src/integration_tests/util/diff_sdpb_out.cxx
  src/integration_tests/util/diff_spectrum.cxx
  src/integration_tests/util/Parse_SDP.cxx
  src/integration_tests/util/process.cxx
  src/integration_tests/util/Test_Case_Runner.cxx
  src/integration_tests/cases/approx_objective.test.cxx
  src/integration_tests/cases/end-to-end.test.cxx
  src/integration_tests/cases/pmp2functions.test.cxx
  src/integration_tests/cases/pmp2sdp.test.cxx
  src/integration_tests/cases/pmp2sdp_options.test.cxx
  src/integration_tests/cases/SDPLIB.test.cxx
  src/integration_tests/cases/sdpb.test.cxx)
target_include_directories(integration_tests PRIVATE src "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/apps")
# Boost.DLL needs libdl for glibc < 2.34
target_link_libraries(integration_tests PRIVATE sdpb_lib Elemental::El catch2 ${CMAKE_DL_LIBS})
if(TARGET Boost::process)
  target_link_libraries(integration_tests PRIVATE Boost::process)
endif()

add_executable(unit_tests
  src/unit_tests/main.cxx
  src/unit_tests/cases/BigFloat.test.cxx
  src/unit_tests/cases/Boost_Float.test.cxx
  src/unit_tests/cases/Cgroup_Memory.test.cxx
  src/unit_tests/cases/Cholesky_Factor.test.cxx
  src/unit_tests/cases/Environment.test.cxx
  src/unit_tests/cases/interpolation_primes.test.cxx
  src/unit_tests/cases/Line_Input.test.cxx
  src/unit_tests/cases/Matrix.test.cxx
  src/unit_tests/cases/Memory_Pool.test.cxx
  src/unit_tests/cases/Memory_Tracker.test.cxx
  src/unit_tests/cases/PMP_Source.test.cxx
  src/unit_tests/cases/read_cbor.test.cxx
  src/unit_tests/cases/Q_Cholesky.test.cxx
  src/unit_tests/cases/SDPA.test.cxx
  src/unit_tests/cases/Solver_Parameters.test.cxx
  src/unit_tests/cases/Solver_Runtime.test.cxx
  src/unit_tests/cases/Staircase_Matrix.test.cxx
  src/unit_tests/cases/centrality_correction.test.cxx
  src/unit_tests/cases/Timers.test.cxx
  src/unit_tests/cases/block_data_serialization.test.cxx
  src/unit_tests/cases/block_mapping.test.cxx
  src/unit_tests/cases/boost_serialization.test.cxx
  src/unit_tests/cases/constraint_residues.test.cxx
  src/unit_tests/cases/refine_point.test.cxx
  src/unit_tests/cases/refine_point_sdpa.test.cxx
  src/unit_tests/cases/combine_rows.test.cxx
  src/unit_tests/cases/optimality.test.cxx
  src/unit_tests/cases/problem_record.test.cxx
  src/unit_tests/cases/direction_error.test.cxx
  src/unit_tests/cases/encoding_points.test.cxx
  src/unit_tests/cases/working_basis.test.cxx
  src/unit_tests/cases/gather_bytes.test.cxx
  src/unit_tests/cases/iterations_json.test.cxx
  src/unit_tests/cases/json.test.cxx
  src/unit_tests/cases/launch.test.cxx
  src/unit_tests/cases/multimodular.test.cxx
  src/unit_tests/cases/output_paths.test.cxx
  src/unit_tests/cases/pmp_sampling.test.cxx
  src/unit_tests/cases/read_xml.test.cxx
  src/unit_tests/cases/sampling_teams.test.cxx
  src/unit_tests/cases/share_processors.test.cxx
  src/unit_tests/cases/solve.test.cxx
  src/unit_tests/cases/step_with_enough_bits.test.cxx
  src/unit_tests/cases/z_normalization.test.cxx)
target_include_directories(unit_tests PRIVATE src "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/apps")
# The tests provoke many errors, and each one prints a stack trace. Looking up its source lines starts tens of processes
# and takes seconds. So the tests use Boost's basic stack trace, which has only addresses: the first library counts.
if(Boost_stacktrace_basic_FOUND)
  target_link_libraries(unit_tests PRIVATE Boost::stacktrace_basic)
endif()
target_link_libraries(unit_tests PRIVATE sdpb_lib Elemental::El catch2)

# Tests for ctest

# MPI launcher, must accept "-n <processes>"
set(SDPB_TEST_MPIRUN "" CACHE STRING "MPI launcher for tests, e.g. 'srun --mpi=pmi2'. Empty: use mpiexec")
set(mpirun_command "${SDPB_TEST_MPIRUN}")
if(NOT mpirun_command)
  if(MPIEXEC_EXECUTABLE)
    set(mpirun_command "${MPIEXEC_EXECUTABLE}")
    execute_process(COMMAND "${MPIEXEC_EXECUTABLE}" --version OUTPUT_VARIABLE version ERROR_QUIET)
    # Open MPI refuses to start more processes than CPU cores, and binds each of
    # two processes to one core, where sdpb needs two threads per process
    if(version MATCHES "Open MPI|OpenRTE")
      string(APPEND mpirun_command " --oversubscribe --bind-to none")
    endif()
  else()
    # Not found by CMake, look for it in PATH when running tests
    set(mpirun_command mpiexec)
  endif()
endif()
message(STATUS "MPI launcher for tests: ${mpirun_command}")

separate_arguments(mpirun UNIX_COMMAND "${mpirun_command}")
add_test(NAME unit_tests COMMAND ${mpirun} -n 6 $<TARGET_FILE:unit_tests>
  WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
# Skipped above unless there are two processors for each process
add_test(NAME solve COMMAND ${mpirun} -n 2 $<TARGET_FILE:unit_tests> solve
  WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
add_test(NAME line_input COMMAND ${mpirun} -n 2 $<TARGET_FILE:unit_tests> Line_Input
  WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
add_test(NAME refine_point COMMAND ${mpirun} -n 2 $<TARGET_FILE:unit_tests> "[refine_point]"
  WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
# Installs libsdpb to build/test/consumer, builds test/consumer against it and runs it. The
# consumer gets only the install's prefix: the package finds the dependencies this build used.
if(SDPB_INSTALL_LIBRARY)
  add_test(NAME cmake_package COMMAND "${CMAKE_COMMAND}"
    "-DBUILD_DIR=${PROJECT_BINARY_DIR}" "-DSOURCE_DIR=${PROJECT_SOURCE_DIR}"
    "-DMPIRUN=${mpirun_command}" "-DPMP2SDP=$<TARGET_FILE:pmp2sdp>" "-DCONFIG=$<CONFIG>"
    "-DCXX_COMPILER=${CMAKE_CXX_COMPILER}"
    -P "${PROJECT_SOURCE_DIR}/test/consumer/test_cmake_package.cmake")
endif()
# The installed-header lists of CMake and wscript are the same and complete (no build)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME installed_headers COMMAND Python3::Interpreter
    "${PROJECT_SOURCE_DIR}/dev/check_installed_headers.py" "${PROJECT_SOURCE_DIR}")
  add_test(NAME known_answers COMMAND Python3::Interpreter
    "${PROJECT_SOURCE_DIR}/test/known_answers/run.py" "--mpirun=${mpirun_command}" $<TARGET_FILE:sdpb>)
  add_test(NAME interval_answers COMMAND Python3::Interpreter
    "${PROJECT_SOURCE_DIR}/test/known_answers/intervals.py" "--mpirun=${mpirun_command}" $<TARGET_FILE_DIR:sdpb>)
  add_test(NAME state_record COMMAND Python3::Interpreter
    "${PROJECT_SOURCE_DIR}/test/state_record.py" "--mpirun=${mpirun_command}" $<TARGET_FILE:pmp2sdp> $<TARGET_FILE:sdpb>)
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    add_test(NAME interrupted_save COMMAND Python3::Interpreter -B
      "${PROJECT_SOURCE_DIR}/test/interrupted_save.py" "${PROJECT_BINARY_DIR}")
  endif()
  add_test(NAME ope_oracle COMMAND Python3::Interpreter
    "${PROJECT_SOURCE_DIR}/test/ope_oracle.py" "${PROJECT_BINARY_DIR}" ${mpirun} -n 1)
endif()
add_test(NAME working_basis COMMAND bash "${PROJECT_SOURCE_DIR}/test/working_basis.sh" "${PROJECT_BINARY_DIR}")
# pmp2sdp stopped while it writes, by a library built with cc
add_test(NAME pmp2sdp_interrupted_write COMMAND bash "${PROJECT_SOURCE_DIR}/test/pmp2sdp_interrupted_write_test.sh"
  "${PROJECT_BINARY_DIR}" "${PROJECT_SOURCE_DIR}" ${mpirun} -n 1)
# Reads test/data in the source directory, writes test/out in the build directory
add_test(NAME integration_tests COMMAND integration_tests "--mpirun=${mpirun_command}"
  WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
