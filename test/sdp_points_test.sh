#!/usr/bin/env bash
# CTest for sdp_points (src/sdp_points): on a small Ising+T problem (test/data/sdp_points: four continuum blocks of the nmax 3
# toy, one of them 2x2, and the isolated constraint), with two states of one sdpb run (8 and 16 iterations):
#   1. the points at the 8-iteration state are byte-identical to test/data/sdp_points/points.json, which the four-step chain
#      sdp_points replaces (a points script with the det-adj point rule) wrote from the same state;
#   2. the carried state S0 loads on the SDP written at those points (a 0-row sdpb call);
#   3. control: the points at the 16-iteration state differ.
#   4. a rerun of a finished folder does nothing ("done already").
# usage: sdp_points_test.sh <build dir> <source dir> <python> <mpirun ...>
# Exit 77 (skipped) when <python> has no python-flint.
set -uo pipefail
BIN=$1 SRC=$2 PY=$3; shift 3; MPI=("$@")
"$PY" -c 'import flint, numpy' 2>/dev/null || { echo "SKIP: $PY has no python-flint/numpy"; exit 77; }
IN=$SRC/test/data/sdp_points
O=$BIN/test/out/sdp_points; rm -rf "$O"; mkdir -p "$O"
fail=0
run() { echo "+ $*" >> "$O/commands.log"; "$@"; }
ok() { echo "PASS: $*"; }
bad() { echo "FAIL: $*"; fail=1; }
cd "$IN" || exit 1
run "${MPI[@]}" "$BIN/pmp2sdp" --precision 832 --input "$IN/pmp.nsv" --output "$O/sdp" > "$O/pmp2sdp.log" 2>&1 || { bad "pmp2sdp"; exit 1; }
run "${MPI[@]}" "$BIN/sdpb" --precision 832 --sdpDir "$O/sdp" --checkpointDir "$O/ckA" --outDir "$O/outA" --maxIterations 8 \
  --procGranularity 1 > "$O/sdpbA.log" 2>&1 || { bad "sdpb, 8 iterations"; exit 1; }
run "${MPI[@]}" "$BIN/sdpb" --precision 832 --sdpDir "$O/sdp" --initialCheckpointDir "$O/ckA" --checkpointDir "$O/ckB" --outDir "$O/outB" \
  --maxIterations 16 --procGranularity 1 > "$O/sdpbB.log" 2>&1 || { bad "sdpb, 16 iterations"; exit 1; }
for s in A B; do
  run "$BIN/sdp_points" --state "$O/ck$s" --sdp "$O/sdp" --out "$O/points$s" --jobs 2 --python "$PY" -- "${MPI[@]}" > "$O/points$s.log" 2>&1 \
    || { bad "sdp_points at state $s (exit $?; $O/points$s.log)"; exit 1; }
done
# 1. against the four-step chain's points
cmp -s "$O/pointsA/points.json" "$IN/points.json" && ok "points at state A byte-identical to the four-step chain's" \
  || bad "points at state A differ from test/data/sdp_points/points.json"
# 2. S0 loads on the SDP at the new points
run "${MPI[@]}" "$BIN/pmp2sdp" --precision 832 --input "$IN/pmp.nsv" --output "$O/sdpA" --encodingPoints file --encodingPointsFile "$O/pointsA/points.json" \
  > "$O/pmp2sdpA.log" 2>&1 || bad "pmp2sdp at the new points"
run "${MPI[@]}" "$BIN/sdpb" --precision 832 --sdpDir "$O/sdpA" --initialCheckpointDir "$O/pointsA/S0" --checkpointDir "$O/ckS0" --outDir "$O/outS0" \
  --maxIterations 0 --procGranularity 1 > "$O/sdpbS0.log" 2>&1 && [ -f "$O/outS0/out.txt" ] \
  && ok "S0 loads on the SDP at the new points" || bad "S0 does not load ($O/sdpbS0.log)"
# 3. control
cmp -s "$O/pointsB/points.json" "$IN/points.json" && bad "control: points at state B equal state A's (the comparison can't fail)" \
  || ok "control: points at state B differ"
# 4. resume
"$BIN/sdp_points" --state "$O/ckA" --sdp "$O/sdp" --out "$O/pointsA" --python "$PY" -- "${MPI[@]}" 2>&1 | grep -q 'done already' \
  && ok "a finished folder is not redone" || bad "rerun of a finished folder"
exit $fail
