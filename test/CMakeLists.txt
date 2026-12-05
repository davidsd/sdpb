add_library(catch2 STATIC "${PROJECT_SOURCE_DIR}/external/catch2/catch_amalgamated.cpp")
target_include_directories(catch2 PUBLIC "${PROJECT_SOURCE_DIR}/external")
target_compile_definitions(catch2 PUBLIC CATCH_AMALGAMATED_CUSTOM_MAIN)

add_executable(integration_tests
  src/integration_tests/main.cxx
  src/integration_tests/util/Float.cxx
  src/integration_tests/util/diff_outer_limits.cxx
  src/integration_tests/util/diff_sdp.cxx
  src/integration_tests/util/diff_sdpb_out.cxx
  src/integration_tests/util/diff_spectrum.cxx
  src/integration_tests/util/Parse_SDP.cxx
  src/integration_tests/util/process.cxx
  src/integration_tests/util/Test_Case_Runner.cxx
  src/integration_tests/cases/end-to-end.test.cxx
  src/integration_tests/cases/outer_limits.test.cxx
  src/integration_tests/cases/pmp2sdp.test.cxx
  src/integration_tests/cases/SDPLIB.test.cxx
  src/integration_tests/cases/resident.test.cxx
  src/integration_tests/cases/sdpb.test.cxx
  src/integration_tests/cases/sdp_reencode.test.cxx)
target_include_directories(integration_tests PRIVATE src)
# Boost.DLL needs libdl for glibc < 2.34
target_link_libraries(integration_tests PRIVATE sdpb_util catch2 ${CMAKE_DL_LIBS})
if(TARGET Boost::process)
  target_link_libraries(integration_tests PRIVATE Boost::process)
endif()

add_executable(unit_tests
  src/unit_tests/main.cxx
  src/unit_tests/cases/Boost_Float.test.cxx
  src/unit_tests/cases/LPT_scheduling.test.cxx
  src/unit_tests/cases/Matrix_Normalizer.test.cxx
  src/unit_tests/cases/Flat_Block.test.cxx
  src/unit_tests/cases/Memory_Tracker.test.cxx
  src/unit_tests/cases/Timers.test.cxx
  src/unit_tests/cases/batch_crt.test.cxx
  src/unit_tests/cases/blas_residues.test.cxx
  src/unit_tests/cases/block_data_serialization.test.cxx
  src/unit_tests/cases/block_mapping.test.cxx
  src/unit_tests/cases/boost_serialization.test.cxx
  src/unit_tests/cases/calculate_matrix_square.test.cxx
  src/unit_tests/cases/copy_matrix.test.cxx
  src/unit_tests/cases/create_blas_job_schedule.test.cxx
  src/unit_tests/cases/fixed_width_bilinear.test.cxx
  src/unit_tests/cases/fixed_width_stages.test.cxx
  src/unit_tests/cases/get_syrk_Q_config.test.cxx
  src/unit_tests/cases/json.test.cxx
  src/unit_tests/cases/multimodular_blas.test.cxx
  src/unit_tests/cases/pmp_sampling.test.cxx
  src/unit_tests/cases/q_sub_grids.test.cxx
  src/unit_tests/cases/read_assemble_direct.test.cxx
  src/unit_tests/cases/Sparse_Block_Matrix.test.cxx
  src/unit_tests/cases/shared_window.test.cxx
  src/unit_tests/cases/spectrum_zero_test.test.cxx
  src/unit_tests/cases/error_floor.test.cxx
  src/unit_tests/cases/symmetric_update.test.cxx
  src/unit_tests/cases/trsm_large.test.cxx
  src/unit_tests/cases/two_set_encoding.test.cxx
  src/unit_tests/cases/z_normalization.test.cxx
  ${PROJECT_SOURCE_DIR}/src/spectrum/compute_spectrum/find_zeros.cxx
  ${PROJECT_SOURCE_DIR}/src/spectrum/compute_spectrum/mpsolve.cxx)
target_include_directories(unit_tests PRIVATE src)
target_link_libraries(unit_tests PRIVATE pmp_read pmp2sdp_lib sdp_solve MPSolve::MPSolve catch2)

# Tests for ctest

# MPI launcher, must accept "-n <processes>"
set(SDPB_TEST_MPIRUN "" CACHE STRING "MPI launcher for tests, e.g. 'srun --mpi=pmi2'. Empty: use mpiexec")
set(mpirun_command "${SDPB_TEST_MPIRUN}")
if(NOT mpirun_command)
  if(MPIEXEC_EXECUTABLE)
    set(mpirun_command "${MPIEXEC_EXECUTABLE}")
    execute_process(COMMAND "${MPIEXEC_EXECUTABLE}" --version OUTPUT_VARIABLE version ERROR_QUIET)
    # Open MPI refuses to start more processes than CPU cores
    if(version MATCHES "Open MPI|OpenRTE")
      string(APPEND mpirun_command " --oversubscribe")
    endif()
  else()
    # Not found by CMake, look for it in PATH when running tests
    set(mpirun_command mpiexec)
  endif()
endif()
message(STATUS "MPI launcher for tests: ${mpirun_command}")

separate_arguments(mpirun UNIX_COMMAND "${mpirun_command}")
# calculate_matrix_square test requires a multiple of 6 processes
add_test(NAME unit_tests COMMAND ${mpirun} -n 6 $<TARGET_FILE:unit_tests>)
# Reads test/data in the source directory, writes test/out in the build directory
add_test(NAME integration_tests COMMAND integration_tests "--mpirun=${mpirun_command}"
  WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")

# sdp_points (src/sdp_points): points at a state, byte-identical to the four-step chain it replaces.
# Needs a Python with python-flint and numpy (src/sdp_points/requirements.txt); skipped without one.
set(SDPB_TEST_PYTHON "python3" CACHE STRING "Python with python-flint and numpy for the sdp_points test")
add_test(NAME sdp_points COMMAND bash "${PROJECT_SOURCE_DIR}/test/sdp_points_test.sh" "${PROJECT_BINARY_DIR}"
  "${PROJECT_SOURCE_DIR}" "${SDPB_TEST_PYTHON}" ${mpirun} -n 2)
set_tests_properties(sdp_points PROPERTIES SKIP_RETURN_CODE 77)

# sdpb_resident_client (src/sdpb/resident): a real resident sdpb driven through the installed client, two calls byte-identical
# to chained sdpb runs, and three failing controls
add_test(NAME sdpb_resident_client COMMAND bash "${PROJECT_SOURCE_DIR}/test/sdpb_resident_client_test.sh" "${PROJECT_BINARY_DIR}"
  "${PROJECT_SOURCE_DIR}" ${mpirun} -n 2)
# a restart (and stop_others) waits for the old launcher to exit, so that the new process measures MemAvailable with the old ranks
# gone; no MPI, no sdpb: a fake resident process whose launcher outlives its exit.json
add_test(NAME sdpb_resident_client_restart_wait COMMAND python3
  "${PROJECT_SOURCE_DIR}/test/sdpb_resident_client_restart_wait_test.py" "${PROJECT_BINARY_DIR}/sdpb_resident_client")
