#!/usr/bin/env bash
# CTest for sdpb_resident_client (src/sdpb/resident/sdpb_resident_client): a real resident sdpb
# (--controlDir) driven through the installed client, against chained sdpb runs.
#
# Data: SingletScalarAllowed_test_nmax6 (as the resident integration test): SDP A from its dual_feasible_jump input, SDP B from
# its primal_feasible_jump input (they differ in the spin-0 gap block). Calls, all with the same options and one checkpoint
# directory per route:
#   file route:  sdpb on A, then sdpb on B (from A's final checkpoint)
#   client:      sdpb_resident_client on A (starts the resident process), then on B (update_sdp + solve in the same process)
# Checks:
#   1. both client calls exit 0, the second in the process the first started (one "started resident sdpb" line, an update_sdp);
#   2. after each call, out.txt (but its "Solver runtime" line), y.txt, z.txt and the checkpoint files are byte-identical to the
#      file route's;
#   3. control: a solve the process refuses (an option it can't parse) exits 1 with the process's error, the process stays up;
#   4. control: the process killed during a solve: the client exits 1 within the time limit (no hang);
#   5. control: an sdpb that dies at start-up (before ready.json): exit 1, and its error copied from sdpb.log.
# Every client call runs under `timeout`: a hang is a failure, not a stuck CTest.
# usage: sdpb_resident_client_test.sh <build dir> <source dir> <mpirun ...>   (e.g. ... mpiexec --oversubscribe -n 2)
set -uo pipefail
BIN=$1 SRC=$2; shift 2; MPI=("$@")
CLIENT=$BIN/sdpb_resident_client
[ -x "$CLIENT" ] || { echo "FAIL: no $CLIENT"; exit 1; }
D=$SRC/test/data/end-to-end_tests/SingletScalarAllowed_test_nmax6
O=$BIN/test/out/sdpb_resident_client; rm -rf "$O"; mkdir -p "$O"
fail=0
ok() { echo "PASS: $*"; }
bad() { echo "FAIL: $*"; fail=1; }
stop_resident() { # stop_resident CTL: the stop file, then wait (30 s) for exit.json
  [ -d "$1" ] || return 0; touch "$1/stop"
  for _ in $(seq 1 300); do [ -f "$1/exit.json" ] && return 0; sleep 0.1; done
}
cleanup() { for c in "$O"/ck*.resident; do stop_resident "$c"; done; }
trap cleanup EXIT

# the two SDPs: the changed block first, then the 12 common files
changed_A=mat_huHER-bgnrovCSCBgKZ40XuFTcLhpW6hNmHx0gQEbwM.json
changed_B=mat_RfFLGRJJdlsbUjbyx3vPfOJ2OVffJDUPiaJFv6v7euI.json
A=$D/dual_feasible_jump/input/json; B=$D/primal_feasible_jump/input/json
for s in A B; do
  first=$A/$changed_A; [ $s = B ] && first=$B/$changed_B
  { printf '%s\0' "$first"; for f in "$A"/*.json; do [ "$(basename "$f")" = $changed_A ] || printf '%s\0' "$f"; done; } > "$O/pmp_$s.nsv"
  "${MPI[@]}" "$BIN/pmp2sdp" --precision 384 --input "$O/pmp_$s.nsv" --output "$O/sdp_$s" > "$O/pmp2sdp_$s.log" 2>&1 \
    || { bad "pmp2sdp $s ($O/pmp2sdp_$s.log)"; exit 1; }
done
ARGS=(--precision 384 --procGranularity 1 --maxSharedMemory=100.1K --checkpointInterval 3600 --maxRuntime 1341
  --dualityGapThreshold 1.0e-30 --primalErrorThreshold 1.0e-200 --dualErrorThreshold 1.0e-200
  --initialMatrixScalePrimal 1.0e20 --initialMatrixScaleDual 1.0e20 --maxIterations 1000 --verbosity 1
  --writeSolution y,z --detectPrimalFeasibleJump --detectDualFeasibleJump)
export RESIDENT_SDPB=$BIN/sdpb RESIDENT_LAUNCH="${MPI[*]}" RESIDENT_REGISTRY=$O/registry RESIDENT_IDLE=120
same() { # same LABEL DIR1 DIR2 CK1 CK2: out.txt (no runtime), y.txt, z.txt, checkpoint files
  local f d=0
  cmp -s <(grep -v '^Solver runtime' "$2/out.txt") <(grep -v '^Solver runtime' "$3/out.txt") || { d=1; echo "  out.txt differs"; }
  for f in y.txt z.txt; do cmp -s "$2/$f" "$3/$f" || { d=1; echo "  $f differs"; }; done
  local n=0; for f in "$4"/checkpoint_*; do n=$((n + 1)); cmp -s "$f" "$5/$(basename "$f")" || { d=1; echo "  $(basename "$f") differs"; }; done
  [ $n -gt 0 ] || { d=1; echo "  no checkpoint files in $4"; }
  [ $d = 0 ] && ok "$1: outputs and $n checkpoint files identical to the file route's" || bad "$1: differs from the file route"
}
# file route
for k in 1 2; do s=A; [ $k = 2 ] && s=B
  "${MPI[@]}" "$BIN/sdpb" "${ARGS[@]}" --sdpDir "$O/sdp_$s" --checkpointDir "$O/ckF" --outDir "$O/outF$k" > "$O/file$k.log" 2>&1 \
    || { bad "sdpb, file route call $k ($O/file$k.log)"; exit 1; }
  mkdir -p "$O/ckF.after$k"; cp "$O"/ckF/checkpoint_* "$O/ckF.after$k/"
done
# 1, 2: the client, two calls
for k in 1 2; do s=A; [ $k = 2 ] && s=B
  rc=0; timeout 300 "$CLIENT" "${ARGS[@]}" --sdpDir "$O/sdp_$s" --checkpointDir "$O/ckR" --outDir "$O/outR$k" > "$O/client$k.log" 2>&1 || rc=$?
  [ $rc = 0 ] && ok "client call $k exit 0" || { bad "client call $k: exit $rc ($O/client$k.log)"; cat "$O/client$k.log"; exit 1; }
  same "client call $k" "$O/outF$k" "$O/outR$k" "$O/ckF.after$k" "$O/ckR"
done
n=$(cat "$O/client1.log" "$O/client2.log" | grep -c '^resident_client: started resident sdpb')
[ "$n" = 1 ] && grep -q '^resident_client: call [0-9]* update_sdp' "$O/client2.log" && ok "call 2 ran in the process call 1 started (update_sdp)" \
  || bad "call 2 did not reuse the process ($n start lines)"
# 3: a solve the process refuses: exit 1, the process carries on
rc=0; timeout 120 "$CLIENT" "${ARGS[@]}" --maxIterations=notanumber --sdpDir "$O/sdp_B" --checkpointDir "$O/ckR" --outDir "$O/outR3" \
  > "$O/refused.log" 2>&1 || rc=$?
pid=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["pid"])' "$O/ckR.resident/client.json" 2>/dev/null)
[ $rc = 1 ] && grep -q '^resident_client: error: ' "$O/refused.log" && ok "control: a refused solve exits 1 with the process's error" \
  || bad "control: a refused solve gave exit $rc ($O/refused.log)"
[ -n "$pid" ] && kill -0 "$pid" 2>/dev/null && [ ! -f "$O/ckR.resident/exit.json" ] && ok "control: the process is still up after a refused solve" \
  || bad "control: the process is gone after a refused solve"
stop_resident "$O/ckR.resident"
# 4: the process killed during a solve: exit 1, no hang. A fresh control folder; kill its group once the solve's command is sent.
( timeout 120 "$CLIENT" "${ARGS[@]}" --sdpDir "$O/sdp_A" --checkpointDir "$O/ckK" --outDir "$O/outK" \
    > "$O/killed.log" 2>&1; echo $? > "$O/killed.rc" ) &
for _ in $(seq 1 1200); do [ -f "$O/ckK.resident/cmd.1.json" ] && break; sleep 0.05; done
kpid=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["pid"])' "$O/ckK.resident/client.json" 2>/dev/null)
[ -n "$kpid" ] && kill -KILL -- "-$kpid" 2>/dev/null
wait
rc=$(cat "$O/killed.rc")
if [ ! -f "$O/ckK.resident/cmd.1.json" ] || [ -z "$kpid" ]; then bad "control: no solve command to kill the process under"
elif [ -f "$O/ckK.resident/res.1.json" ]; then bad "control: the solve answered before the kill (the control didn't test anything)"
elif [ "$rc" = 1 ] && grep -q '^resident_client: error: resident sdpb is not running' "$O/killed.log"; then ok "control: the killed process gives exit 1, no hang"
else bad "control: killed process gave exit $rc (124 = a hang) ($O/killed.log)"; fi
# 5: an sdpb that dies at start-up
printf '#!/bin/sh\necho "Process 0 caught error message:"\necho "in main() at stand-in:1: "\necho "  could not open block_info_0.json"\nexit 1\n' > "$O/deadsdpb"
chmod +x "$O/deadsdpb"
rc=0; RESIDENT_SDPB=$O/deadsdpb RESIDENT_LAUNCH=env timeout 120 "$CLIENT" "${ARGS[@]}" --sdpDir "$O/sdp_A" --checkpointDir "$O/ckD" \
  --outDir "$O/outD" > "$O/dead.log" 2>&1 || rc=$?
[ $rc = 1 ] && grep -q 'could not open block_info_0.json' "$O/dead.log" && ok "control: sdpb dying at start-up gives exit 1 and its error" \
  || bad "control: sdpb dying at start-up gave exit $rc ($O/dead.log)"
exit $fail
