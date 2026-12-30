#!/bin/sh

usage() {
  echo "Usage: ./test/run_all_tests.sh [--build-dir=DIR] [MPI_RUN_COMMAND...]"
  echo "DIR contains unit_tests and integration_tests. By default, DIR=build in the sdpb root directory."
  echo "Pass custom mpirun command line as arguments to the testing script, e.g.:"
  echo "  ./test/run_all_tests.sh mpirun"
  echo "  ./test/run_all_tests.sh srun --mpi=pmi2"
  echo "This command will be stored in MPI_RUN_COMMAND variable."
  echo "By default, MPI_RUN_COMMAND=mpirun --oversubscribe --bind-to none"
}

# Options come before MPI_RUN_COMMAND.
# Resolve DIR before changing the working directory.
BUILD_DIR=""
while [ $# -ge 1 ]; do
  case "$1" in
    --help)
      usage
      exit
      ;;
    --build-dir=*)
      BUILD_DIR="$(cd "${1#--build-dir=}" && pwd)" || exit 1
      shift
      ;;
    --build-dir)
      [ $# -ge 2 ] || { usage; exit 1; }
      BUILD_DIR="$(cd "$2" && pwd)" || exit 1
      shift 2
      ;;
    *)
      break
      ;;
  esac
done

# Set working directory to sdpb root
script_path="$0" # sdpb/test/run_all_test.sh
cd "$(dirname "$script_path")" || exit 1 # sdpb/test/
cd .. # sdpb/
echo "root directory: $PWD"
[ -n "$BUILD_DIR" ] || BUILD_DIR="$PWD/build"
echo "build directory: $BUILD_DIR"

# setup custom mpirun command, e.g. "srun --mpi=pmi2"
if [ $# -ge 1 ]; then
  MPI_RUN_COMMAND="$*"
  echo "MPI_RUN_COMMAND=$MPI_RUN_COMMAND"
else
  # sdpb needs two threads per process if there are several processes.
  # mpirun would bind each of two processes to one core.
  MPI_RUN_COMMAND="mpirun --oversubscribe --bind-to none"
fi

echo "Checking MPI_RUN_COMMAND=$MPI_RUN_COMMAND"
$MPI_RUN_COMMAND -n 6 echo Hello >/dev/null
ret=$?
if [ $ret -ne 0 ]
then
  echo "Failed: $ret"
  exit $ret
fi

# Find valid time command
# /usr/bin/time
if /usr/bin/time -- $MPI_RUN_COMMAND -n 6 echo Hello >/dev/null 2>&1; then
    TIME_CMD="/usr/bin/time --"
# Built-in time function (e.g. bash)
elif time $MPI_RUN_COMMAND -n 6 echo Hello >/dev/null 2>&1; then
    TIME_CMD="time"
# fallback: no timing, just run tests.
else
    TIME_CMD=""
fi

# Run unit_tests and integration_tests with timing info and custom mpirun command
# For more command-line options, see
# https://github.com/catchorg/Catch2/blob/devel/docs/command-line.md

echo $TIME_CMD $MPI_RUN_COMMAND -n 6 "$BUILD_DIR/unit_tests" --durations yes
$TIME_CMD $MPI_RUN_COMMAND -n 6 "$BUILD_DIR/unit_tests" --durations yes || { exit $?; }

# These need more processors than processes. With fewer than four, they are skipped here too
echo $TIME_CMD $MPI_RUN_COMMAND -n 2 "$BUILD_DIR/unit_tests" "solve,warn_if_bound_to_one_core,[refine_point]" --allow-running-no-tests
$TIME_CMD $MPI_RUN_COMMAND -n 2 "$BUILD_DIR/unit_tests" "solve,warn_if_bound_to_one_core,[refine_point]" --allow-running-no-tests || { exit $?; }

# integration_tests
echo $TIME_CMD "$BUILD_DIR/integration_tests" --durations yes --mpirun="$MPI_RUN_COMMAND"
$TIME_CMD "$BUILD_DIR/integration_tests" --durations yes --mpirun="$MPI_RUN_COMMAND" || { exit $?; }

bash test/working_basis.sh "$BUILD_DIR" || { exit $?; }

# Problems whose answers are known exactly
echo $TIME_CMD test/known_answers/run.py --mpirun="$MPI_RUN_COMMAND" "$BUILD_DIR/sdpb"
$TIME_CMD python3 test/known_answers/run.py --mpirun="$MPI_RUN_COMMAND" "$BUILD_DIR/sdpb" || { exit $?; }

$TIME_CMD python3 test/known_answers/intervals.py --mpirun="$MPI_RUN_COMMAND" "$BUILD_DIR" || { exit $?; }

# A saved state starts only the problem that it belongs to
echo $TIME_CMD test/state_record.py --mpirun="$MPI_RUN_COMMAND" "$BUILD_DIR/pmp2sdp" "$BUILD_DIR/sdpb"
$TIME_CMD python3 test/state_record.py --mpirun="$MPI_RUN_COMMAND" "$BUILD_DIR/pmp2sdp" "$BUILD_DIR/sdpb" || { exit $?; }

echo $TIME_CMD test/ope_oracle.py "$BUILD_DIR" $MPI_RUN_COMMAND -n 1
$TIME_CMD python3 test/ope_oracle.py "$BUILD_DIR" $MPI_RUN_COMMAND -n 1 || { exit $?; }

echo "$0: ALL TESTS PASSED"