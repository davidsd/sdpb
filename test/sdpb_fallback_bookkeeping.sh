#!/bin/bash
# sdpb_fallback's per-rung bookkeeping with a fake sdpb (no build, no MPI; seconds). Rung 128
# requests a fallback (exit 3, fallback.json, out.txt); rung 256 either ends cleanly (exit 0, out.txt) or dies without writing
# out.txt (exit 143, as a cancelled srun step). Every rung writes a checkpoint (checkpoint.json with its precision in
# "options", as SDPB's, and a file naming its rung).
# A rung that dies must be reported with its own rc, not with the previous rung's terminateReason.
# (a): after a fallback, <checkpointDir> holds the last rung's checkpoint and the first rung's is set aside as
#   <checkpointDir>.fallback-1-<bits>; out.txt records the last rung's precision, with or without a fallback.
# (b): a call starts at its starting state's rung (the first rung at or above the precision the state records:
#   checkpoint.json, else a text state's out.txt); a state above every rung: the top rung; none recorded: the bottom rung.
#   The same for a neighbour's state (--initialCheckpointDir) and for the call's own --checkpointDir (c). Chained: a warm
#   call from a fallen-back call's checkpoint folder starts at that call's last rung.
# (e): a climb for a feasible-jump check (dual_jump, primal_jump) is the state's like any other: the next call starts there.
# (g): a rung after a fallback that dies before its first checkpoint leaves <checkpointDir> the first rung's.
# usage: bash test/sdpb_fallback_bookkeeping.sh   (exit 0 = pass; SDPB_FALLBACK=<path> tests another copy, e.g. the
# build's, as integration_tests does)
set -u
H=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); FB=${SDPB_FALLBACK:-$H/src/sdpb/sdpb_fallback}
D=$(mktemp -d) || exit 1; trap 'rm -rf "$D"' EXIT; mkdir -p "$D/bin"
cat > "$D/bin/sdpb" <<'SH'
#!/bin/bash
p=""; sdp=""; for a in "$@"; do [ "$p" = --sdpDir ] && sdp=$a; p=$a; done
out=""; ck=""; prec=""; init=""; mrt=""
while [ $# -gt 0 ]; do case $1 in --outDir) out=$2; shift 2;; --checkpointDir) ck=$2; shift 2;; --precision) prec=$2; shift 2;;
  --initialCheckpointDir) init=$2; shift 2;; --maxRuntime) mrt=$2; shift 2;; *) shift;; esac; done
echo "$prec ${init:-none}" >> "$FAKE_CALLS"
echo "$prec ${mrt:-none}" >> "$FAKE_CALLS.maxRuntime"
[ "$prec" = 128 ] && [ -n "${FAKE_SLEEP:-}" ] && sleep "$FAKE_SLEEP"
# as SDPB: a binary SDP loads at its precision or below
if [ -n "$sdp" ] && [ -f "$sdp/block_data_0.bin" ]; then
  sb=$(od -An -t u8 -j 40 -N 8 "$sdp/block_data_0.bin" | tr -d ' ')
  [ -z "$sb" ] || [ "$sb" -ge "$prec" ] || { echo "Read GMP precision: $sb, expected: $prec or more" >&2; exit 1; }
fi
[ "$prec" != 128 ] && [ "${FAKE_DIE_EARLY:-0}" = 1 ] && exit 143   # dies before its first checkpoint
mkdir -p "$out" "$ck"
printf '{\n    "current": 0,\n    "backup": 0,\n    "options": \n{\n    "precision_actual": "999",\n    "precision": "%s",\n    "Q_precision": "7"\n}\n}\n' "$prec" > "$ck/checkpoint.json"
echo "$prec" > "$ck/rung"
if [ "$prec" = 128 ]; then
  mkdir -p "$ck/fallback/iterate"
  echo '{"reason": "'"${FAKE_REASON:-cholesky_schur}"'", "row": 1, "block": 7, "precision": 128, "resumable": true}' > "$ck/fallback/fallback.json"
  printf 'terminateReason = "precision fallback requested";\n' > "$out/out.txt"; exit 3
fi
[ "${FAKE_DIE:-0}" = 1 ] && exit 143
[ -n "${FAKE_TR:-}" ] && { printf 'terminateReason = "%s";\n' "$FAKE_TR" > "$out/out.txt"; exit 0; }
printf 'terminateReason = "primal feasible jump detected";\n' > "$out/out.txt"; exit 0
SH
chmod +x "$D/bin/sdpb"
# A stand-in pmp2sdp beside sdpb: writes <output>/block_data_0.bin with --precision in its header (u64 at byte 40) and
# control.json with its command; logs its arguments; FAKE_PMP_FAIL=1 fails it
cat > "$D/bin/pmp2sdp" <<'SH'
#!/bin/bash
echo "$*" >> "$FAKE_PMP"
[ "${FAKE_PMP_FAIL:-0}" = 1 ] && { echo "pmp2sdp: no such input" >&2; exit 1; }
out=""; prec=""; prev=""
for a in "$@"; do case $a in --output=*) out=${a#*=} ;; --precision=*) prec=${a#*=} ;; esac
  [ "$prev" = --output ] && out=$a; [ "$prev" = --precision ] && prec=$a; prev=$a; done
mkdir -p "$out" && python3 -c 'import struct,sys; open(sys.argv[1],"wb").write(b"\0"*40+struct.pack("<Q",int(sys.argv[2])))' "$out/block_data_0.bin" "$prec"
printf '{\n  "num_blocks": 1,\n  "command": "%s"\n}\n' "$0 $*" > "$out/control.json"
SH
chmod +x "$D/bin/pmp2sdp"
export FAKE_PMP=$D/pmp
export FAKE_CALLS=$D/calls
fail=0; check() { if eval "$2"; then echo "pass: $1"; else echo "FAIL: $1"; fail=1; fi; }
# run [LADDER [INIT [CK]]]: one call with --checkpointDir $D/CK (default ck), --outDir $D/out
run() {
  local c=$D/${3:-ck}
  rm -rf "$D/out" "$c" "$c.fallback"* "$D/calls"
  local init=(); [ -n "${2:-}" ] && init=(--initialCheckpointDir "$2")
  (cd "$D" && bash "$FB" --ladder "${1:-128,256,384}" -- "$D/bin/sdpb" --sdpDir "$D/sdp" --outDir "$D/out" --checkpointDir "$c" \
    "${init[@]}" > "$D/log" 2>&1); echo $? > "$D/rc"
}
starts() { [ "$(head -1 "$D/calls" | cut -d' ' -f1)" = "$1" ]; }  # the call's first launch was at $1 bits

export FAKE_DIE=0; run
check "clean rung 2: rc 0" '[ "$(cat $D/rc)" = 0 ]'
check "clean rung 2: its own terminateReason" 'grep -q "256 bits ended (primal feasible jump detected) after 1 fallback" $D/log'
check "clean rung 2: final out.txt records the fallback" 'grep -q "^fallbacks *= 1;" $D/out/out.txt'
check "rung 1 out.txt kept in its record" 'grep -q "precision fallback requested" $D/ck.fallback/rung-1-128/out.txt'
# (a)
check "(a) ck/ is the last rung's checkpoint" '[ "$(cat $D/ck/rung)" = 256 ] && grep -q "\"precision\": \"256\"" $D/ck/checkpoint.json'
check "(a) the first rung's checkpoint set aside, with its fallback iterate" '[ "$(cat $D/ck.fallback-1-128/rung)" = 128 ] && [ -d $D/ck.fallback-1-128/fallback/iterate ]'
check "(a) no rung folder left besides" '[ ! -e $D/ck.fallback-2-256 ]'
check "(a) out.txt records the last rung" 'grep -q "^precision *= 256;" $D/out/out.txt'
check "(a) the move is in the summary" 'grep -q "is now $D/ck; the first rung.s is $D/ck.fallback-1-128" $D/ck.fallback/summary.txt'
cp -r "$D/ck" "$D/donor-ck"; cp -r "$D/out" "$D/donor-out"
export FAKE_DIE=1; run; unset FAKE_DIE
check "dying rung 2: rc 143" '[ "$(cat $D/rc)" = 143 ]'
check "dying rung 2: reported by its rc, not rung 1's terminateReason" 'grep -q "256 bits ended (rc 143)" $D/log && ! grep -q "256 bits ended (precision fallback requested)" $D/log'
check "dying rung 2: summary says no out.txt" 'grep -q "rung 2: 256 bits, rc 143, .*no out.txt" $D/ck.fallback/summary.txt'
# no fallback
run 256,384
check "no fallback: rc 0, one launch at 256" '[ "$(cat $D/rc)" = 0 ] && [ "$(wc -l < $D/calls)" = 1 ] && starts 256'
check "no fallback: ck/ stays, nothing set aside" '[ "$(cat $D/ck/rung)" = 256 ] && ! ls -d $D/ck.fallback-* > /dev/null 2>&1'
check "no fallback: out.txt records its precision, no fallbacks line" 'grep -q "^precision *= 256;" $D/out/out.txt && ! grep -q "^fallbacks" $D/out/out.txt'
# (b)
run 128,256,384 "$D/donor-ck"
check "(b) from a neighbour's checkpoint at 256: starts at 256, one launch, no fallback" 'starts 256 && [ "$(wc -l < $D/calls)" = 1 ] && [ "$(cat $D/rc)" = 0 ] && ! grep -q "^fallbacks" $D/out/out.txt'
check "(b) said in the summary and on stdout" 'grep -q "^start: $D/donor-ck records 256 bits (its rung: 256): ladder 128 256 384 starts at 256" $D/ck.fallback/summary.txt && grep -q "starts at 256" $D/log'
check "(b) the first launch keeps --initialCheckpointDir" '[ "$(head -1 $D/calls)" = "256 $D/donor-ck" ]'
run 128,256,384,512 "$D/donor-ck"
check "(b) records go by the kept ladder" '[ -f $D/ck.fallback/rung-1-256/cmd.txt ] && grep -q -- "--precision 256" $D/ck.fallback/rung-1-256/cmd.txt'
mkdir -p "$D/s384" && echo 'precision = 384;' > "$D/s384/out.txt" && run 128,256,384 "$D/s384"
check "(b) from a state at 384: starts at 384, no fallback" 'starts 384 && [ "$(wc -l < $D/calls)" = 1 ] && [ "$(cat $D/rc)" = 0 ] && grep -q "^precision *= 384;" $D/out/out.txt'
mkdir -p "$D/s300" && echo 'precision = 300;' > "$D/s300/out.txt" && run 128,256,384 "$D/s300"
check "(b) a state between rungs (300): its rung is 384, starts there" 'starts 384 && grep -q "records 300 bits (its rung: 384)" $D/log'
mkdir -p "$D/s128" && echo 'precision = 128;' > "$D/s128/out.txt" && run 128,256,384 "$D/s128"
check "(b) a state at the bottom rung: starts at the bottom, and climbs" 'starts 128 && grep -q "starts at 128" $D/log && [ "$(wc -l < $D/calls)" = 2 ]'
check "(b) the climb resumes from the failing row's iterate" '[ "$(sed -n 2p $D/calls)" = "256 $D/ck.fallback-1-128/fallback/iterate" ] || [ "$(sed -n 2p $D/calls)" = "256 $D/ck/fallback/iterate" ]'
mkdir -p "$D/text" && cp "$D/donor-out/out.txt" "$D/text/" && run 128,256,384 "$D/text"
check "(b) from a text state whose out.txt records 256: starts at 256" 'starts 256 && grep -q "records 256 bits" $D/log'
mkdir -p "$D/high" && echo 'precision = 512;' > "$D/high/out.txt" && run 128,256,384 "$D/high"
check "(b) a state above the top rung: the top rung only" 'starts 384 && [ "$(wc -l < $D/calls)" = 1 ] && grep -q "its rung: above the top rung" $D/log'
mkdir -p "$D/none" && echo 'terminateReason = "x";' > "$D/none/out.txt" && run 128,256,384 "$D/none"
check "(b) a state that records nothing: the bottom rung" 'starts 128 && ! grep -q "^start:" $D/ck.fallback/summary.txt'
run 128,256,384
check "(b) a cold call (empty ck/): the bottom rung" 'starts 128'
run 128,256,384 "$D/s128"; run 128,256,384 "$D/ck" ck2
check "(b) chained: a warm call from the last call's ck/ (256, after a climb) starts at 256" 'starts 256 && [ "$(wc -l < $D/calls)" = 1 ]'
# with per-rung SDPs (as a driver script gives them): the new first rung reads its own
rm -rf "$D/out" "$D/ck" "$D/ck.fallback"* "$D/calls"
(cd "$D" && bash "$FB" --ladder 128,256,384 --rung-sdp "256=$D/sdp" --rung-sdp "384=$D/sdp.rung-384" -- "$D/bin/sdpb" --sdpDir "$D/sdp" \
  --outDir "$D/out" --checkpointDir "$D/ck" --initialCheckpointDir "$D/high" > "$D/log" 2>&1)
check "(b) --rung-sdp: a state above the top starts at the top rung on its own SDP" 'grep -q -- "--sdpDir $D/sdp.rung-384" $D/ck.fallback/rung-1-384/cmd.txt'
# (c): the floor within a point. again [LADDER]: the next call of the same point, from its own ck/ (not cleared), no
# --initialCheckpointDir
again() {
  rm -rf "$D/out" "$D/ck.fallback"* "$D/calls"
  (cd "$D" && bash "$FB" --ladder "${1:-128,256,384}" -- "$D/bin/sdpb" --sdpDir "$D/sdp" --outDir "$D/out" --checkpointDir "$D/ck" \
    > "$D/log" 2>&1); echo $? > "$D/rc"
}
run 128,256,384 "$D/s128"
check "(c) a point's first call from a neighbour at 128: climbs to 256" 'starts 128 && [ "$(wc -l < $D/calls)" = 2 ] && [ "$(cat $D/ck/rung)" = 256 ]'
again
check "(c) the point's next call, from its own ck/ at 256: starts at 256, one launch, no fallback" 'starts 256 && [ "$(wc -l < $D/calls)" = 1 ] && [ "$(cat $D/rc)" = 0 ] && ! grep -q "^fallbacks" $D/out/out.txt'
check "(c) said in the summary" 'grep -q "^start: $D/ck records 256 bits (its rung: 256): ladder 128 256 384 starts at 256" $D/ck.fallback/summary.txt'
check "(c) no --initialCheckpointDir added" '[ "$(head -1 $D/calls)" = "256 none" ]'
again
check "(c) and the one after: still 256" 'starts 256 && [ "$(wc -l < $D/calls)" = 1 ]'
again 256,384,512
check "(c) a state at the bottom rung of another ladder: the bottom" 'starts 256'
echo 'precision = 300;' > "$D/ck/out.txt"; rm -f "$D/ck/checkpoint.json"; again 128,256,384
check "(c) a state between rungs (300) in its own ck/: its rung, 384" 'starts 384 && grep -q "records 300 bits (its rung: 384)" $D/log'
echo 'precision = 512;' > "$D/ck/out.txt"; rm -f "$D/ck/checkpoint.json"; again 128,256,384
check "(c) a state above every rung in its own ck/: the top rung" 'starts 384 && [ "$(wc -l < $D/calls)" = 1 ]'
rm -rf "$D/ck"; mkdir -p "$D/ck"; echo 'terminateReason = "x";' > "$D/ck/out.txt"; again 128,256,384
check "(c) its own ck/ records nothing: the bottom rung" 'starts 128'
# (e): a climb for a feasible-jump check is the state's like any other. FAKE_REASON sets rung 128's fallback reason.
FAKE_REASON=dual_jump run 128,256,384
check "(e) a dual_jump climb 128 -> 256: the call ends at 256, nothing but its checkpoint records a rung" '[ "$(cat $D/rc)" = 0 ] && [ "$(cat $D/ck/rung)" = 256 ] && [ ! -e $D/ck/state_rung ]'
again
check "(e) the point's next call starts at 256" 'starts 256 && [ "$(wc -l < $D/calls)" = 1 ]'
FAKE_REASON=primal_jump run 128,256,384; cp -r "$D/ck" "$D/jump-ck"
run 128,256,384 "$D/jump-ck" ck3
check "(e) a neighbour's state after a primal_jump climb: starts at 256" 'starts 256 && grep -q "records 256 bits (its rung: 256)" $D/log'
# (d): the rung SDPs as sdpb_fallback's behaviour. sdp128 is a binary SDP written at 128 bits by (the stand-in) pmp2sdp, from
# the command its control.json records; rungs above 128 read their own SDP, written from it on first use
mksdp() { # mksdp DIR BITS [COMMAND]: a binary SDP at BITS bits; its control.json records COMMAND (default: the stand-in pmp2sdp's)
  rm -rf "$1" "$1".rung-*; mkdir -p "$1"
  python3 -c 'import struct,sys; open(sys.argv[1],"wb").write(b"\0"*40+struct.pack("<Q",int(sys.argv[2])))' "$1/block_data_0.bin" "$2"
  printf '{\n  "num_blocks": 1,\n  "command": "%s"\n}\n' "${3:-$D/bin/pmp2sdp --input=$D/pmp.nsv --output=$1 --precision=$2 --reuseSdp $D/old --verbosity 1}" > "$1/control.json"
}
rsdp() { # rsdp LADDER SDP [INIT]: one call on SDP
  rm -rf "$D/out" "$D/ck" "$D/ck.fallback"* "$D/calls" "$D/pmp"
  local init=(); [ -n "${3:-}" ] && init=(--initialCheckpointDir "$3")
  (cd "$D" && bash "$FB" --ladder "$1" -- "$D/bin/sdpb" --sdpDir "$2" --outDir "$D/out" --checkpointDir "$D/ck" "${init[@]}" \
    > "$D/log" 2>&1); echo $? > "$D/rc"
}
mksdp "$D/sdp128" 128; rsdp 128,256 "$D/sdp128"
check "(d) rung SDP: rung 1 falls back, rung 2 ends: rc 0" '[ "$(cat $D/rc)" = 0 ] && [ "$(wc -l < $D/calls)" = 2 ]'
check "(d) rung SDP: written once, from control.json, at the rung's precision, without --precision/--output/--reuseSdp of the SDP" '[ "$(wc -l < $D/pmp)" = 1 ] && [ "$(cat $D/pmp)" = "--input=$D/pmp.nsv --verbosity 1 --precision 256 --output $D/sdp128.rung-256" ]'
check "(d) rung SDP: rung 2 read it, rung 1 the call's SDP" 'grep -q -- "--sdpDir $D/sdp128.rung-256 " $D/ck.fallback/rung-2-256/cmd.txt && grep -q -- "--sdpDir $D/sdp128 " $D/ck.fallback/rung-1-128/cmd.txt'
check "(d) rung SDP: said on stdout and in the summary" 'grep -q "writing the 256-bit rung.s SDP $D/sdp128.rung-256 from $D/sdp128/control.json" $D/log && grep -q "^rung SDP: 256 bits, $D/sdp128.rung-256, written in" $D/ck.fallback/summary.txt'
check "(d) rung SDP: removed once SDPB answered; the call's SDP kept" '[ ! -e $D/sdp128.rung-256 ] && [ -f $D/sdp128/control.json ]'
check "(d) rung SDP: out.txt records 256" 'grep -q "^precision *= 256;" $D/out/out.txt'
# the same SDP, the old way (an explicit --rung-sdp): the stand-in sdpb refuses a 128-bit SDP at 256
rm -rf "$D/out" "$D/ck" "$D/ck.fallback"* "$D/calls" "$D/pmp"
(cd "$D" && bash "$FB" --ladder 128,256 --rung-sdp "256=$D/sdp128" -- "$D/bin/sdpb" --sdpDir "$D/sdp128" --outDir "$D/out" \
  --checkpointDir "$D/ck" > "$D/log" 2>&1); echo $? > "$D/rc"
check "(d) control: the 128-bit SDP named for the 256 rung is refused by the stand-in (rc 1), and nothing is written" '[ "$(cat $D/rc)" = 1 ] && grep -q "Read GMP precision: 128, expected: 256" $D/log && [ ! -e $D/pmp ]'
FAKE_TR="maxRuntime exceeded" rsdp 256,384 "$D/sdp128"
check "(d) the first rung above the SDP writes its SDP too, and a call stopped to be resumed keeps it" '[ "$(wc -l < $D/pmp)" = 1 ] && grep -q "precision 256 --output $D/sdp128.rung-256" $D/pmp && [ -f $D/sdp128.rung-256/control.json ]'
FAKE_TR="maxRuntime exceeded" rsdp 256,384 "$D/sdp128"
check "(d) the next call on the same SDP reads the kept rung SDP, not written again" '[ ! -e $D/pmp ] && grep -q "already written" $D/log && [ "$(cat $D/rc)" = 0 ]'
rsdp 256,384 "$D/sdp128"
check "(d) ... and once it answers (no FAKE_TR), the rung SDP goes" '[ ! -e $D/sdp128.rung-256 ]'
mksdp "$D/sdp256" 256; rsdp 128,256,384 "$D/sdp256" "$D/high"
check "(d) a state above the top on a 256-bit SDP: starts at 384 on its written SDP" 'starts 384 && grep -q "precision 384 --output $D/sdp256.rung-384" $D/pmp && grep -q -- "--sdpDir $D/sdp256.rung-384 " $D/ck.fallback/rung-1-384/cmd.txt'
rsdp 128,256 "$D/sdp256"
check "(d) a ladder at or below the SDP: no rung SDP" '[ ! -e $D/pmp ] && [ "$(wc -l < $D/calls)" = 2 ] && ! ls -d $D/sdp256.rung-* > /dev/null 2>&1'
mksdp "$D/lifted" 256 "/x/lift_sdp.py --in a --out b (from: pmp2sdp --precision 768)"; rsdp 128,256,384 "$D/lifted"
check "(d) a lifted SDP (no pmp2sdp in control.json): rungs above it left out, said; the top rung is its own" 'grep -q "left out the rungs above it (384)" $D/log && [ ! -e $D/pmp ] && ! grep -q "^384" $D/calls && [ "$(cat $D/rc)" = 0 ]'
rsdp 384,512 "$D/lifted"
check "(d) every rung above a lifted SDP: a usage error (exit 2), nothing run" '[ "$(cat $D/rc)" = 2 ] && [ ! -e $D/calls ] && grep -q "every rung (384 512) lies above the SDP.s 256 bits" $D/log'
mksdp "$D/sdp128" 128; FAKE_PMP_FAIL=1 rsdp 128,256 "$D/sdp128"
check "(d) a rung SDP that can't be written: exit 1, its error line, no out.txt left" '[ "$(cat $D/rc)" = 1 ] && grep -q "^sdpb_fallback: error: pmp2sdp of the 256-bit rung.s SDP $D/sdp128.rung-256 failed" $D/log && [ ! -e $D/out/out.txt ]'
mkdir -p "$D/sdpjson" && echo '{}' > "$D/sdpjson/block_data_0.json" && rsdp 128,256 "$D/sdpjson"
check "(d) a JSON SDP: every rung reads it" '[ ! -e $D/pmp ] && grep -q -- "--sdpDir $D/sdpjson " $D/ck.fallback/rung-2-256/cmd.txt'
mv "$D/bin/pmp2sdp" "$D/pmp2sdp.away"; mksdp "$D/sdp128" 128; rsdp 128,256 "$D/sdp128"
check "(d) no pmp2sdp beside sdpb: the rungs above the SDP left out, said" 'grep -q "there is no $D/bin/pmp2sdp to write a rung SDP with: left out the rungs above it (256)" $D/log'
mv "$D/pmp2sdp.away" "$D/bin/pmp2sdp"
# the SDP's precision is read from its header (block_data_0.bin), not from control.json
mksdp "$D/says768" 512 "$D/bin/pmp2sdp --precision 768 --input /x/a.nsv --output /x/s"; rsdp 128,768 "$D/says768"
check "(d) the header, not control.json, is read: blocks at 512 whose command says 768 get a 768 rung SDP" 'grep -q "precision 768 --output $D/says768.rung-768" $D/pmp && grep -q -- "--sdpDir $D/says768.rung-768 " $D/ck.fallback/rung-2-768/cmd.txt && [ "$(cat $D/rc)" = 0 ]'
mkdir -p "$D/short" && head -c 20 /dev/zero > "$D/short/block_data_0.bin" && rsdp 128,256 "$D/short"
check "(d) a truncated header: the SDP's precision unknown, every rung reads it (as before w9)" '[ ! -e $D/pmp ] && grep -q -- "--sdpDir $D/short " $D/ck.fallback/rung-2-256/cmd.txt'
mksdp "$D/lifted" 512 "/x/lift_sdp.py --prec 512 (from: pmp2sdp --precision 768)"; mksdp "$D/lifted.rung-768" 768 "/x/lift_sdp.py --prec 768"
rsdp 128,768 "$D/lifted"
check "(d) a lifted SDP whose rung SDP exists already: the rung stays and reads it, nothing written" '[ ! -e $D/pmp ] && [ "$(cat $D/rc)" = 0 ] && grep -q -- "--sdpDir $D/lifted.rung-768 " $D/ck.fallback/rung-2-768/cmd.txt'
mksdp "$D/lifted768" 768 "/x/lift_sdp.py --prec 768 (from: pmp2sdp --precision 768)"; rsdp 256,384,512,768,1024 "$D/lifted768"
check "(d) a lifted SDP at 768: 1024 left out the same way" 'grep -q "left out the rungs above it (1024)" $D/log && [ "$(cat $D/rc)" = 0 ]'
mksdp "$D/oneline" 128 && python3 -c 'import json,sys; json.dump({"num_blocks": 1, "command": sys.argv[2]}, open(sys.argv[1], "w"))' "$D/oneline/control.json" "$D/bin/pmp2sdp --input /x/a.nsv --precision 128 --output /x/o" && rsdp 128,256 "$D/oneline"
check "(d) a control.json on one line (json.dump's layout) is read too" 'grep -q "precision 256 --output $D/oneline.rung-256" $D/pmp && [ "$(cat $D/rc)" = 0 ]'
# (f) without --deadline, --maxRuntime is the whole call's. The first rung gets it as given; a rung
# after a fallback gets what is left (the 128-bit rung here takes 3 s); a later rung with 60 s or less left does not start
# (exit 4) and the call's checkpoint stays the first rung's, to resume from.
mrt() { # mrt T: one call with --maxRuntime T, ladder 128,256; the 128-bit rung sleeps 3 s
  rm -rf "$D/out" "$D/ck" "$D/ck.fallback"* "$D/calls" "$D/calls.maxRuntime"
  (cd "$D" && FAKE_SLEEP=3 bash "$FB" --ladder 128,256 -- "$D/bin/sdpb" --sdpDir "$D/sdp" --outDir "$D/out" --checkpointDir "$D/ck" \
    --maxRuntime "$1" > "$D/log" 2>&1); echo $? > "$D/rc"
}
rt() { sed -n "s/^$1 //p" "$D/calls.maxRuntime"; }   # the --maxRuntime the rung of $1 bits got
mrt 1000
check "(f) the first rung gets --maxRuntime as given" '[ "$(rt 128)" = 1000 ]'
check "(f) the rung after the fallback gets what is left (994..997 of 1000)" 'r=$(rt 256); [ "$r" -ge 994 ] && [ "$r" -le 997 ] && [ "$(cat $D/rc)" = 0 ]'
check "(f) --maxRuntime is passed once to each rung" '[ "$(grep -o -- "--maxRuntime" $D/ck.fallback/rung-2-256/cmd.txt | wc -l)" = 1 ] && [ "$(grep -o -- "--maxRuntime" $D/ck.fallback/rung-1-128/cmd.txt | wc -l)" = 1 ]'
mrt 62
check "(f) a later rung with <= 60 s left does not start: exit 4, said" '[ "$(cat $D/rc)" = 4 ] && ! grep -q "^256" $D/calls && grep -q "rung 2: no time left of --maxRuntime 62" $D/log'
check "(f) ... and the call's checkpoint is the first rung's, to resume from" '[ "$(cat $D/ck/rung)" = 128 ]'
rm -rf "$D/out" "$D/ck" "$D/ck.fallback"* "$D/calls" "$D/calls.maxRuntime"
(cd "$D" && FAKE_SLEEP=3 bash "$FB" --deadline $(( $(date +%s) + 1120 )) --ladder 128,256 -- "$D/bin/sdpb" --sdpDir "$D/sdp" --outDir "$D/out" \
  --checkpointDir "$D/ck" --maxRuntime 5 > "$D/log" 2>&1)
check "(f) with --deadline, --deadline rules each rung as before (the call's --maxRuntime dropped)" 'r=$(rt 128); [ "$r" -ge 998 ] && [ "$r" -le 1000 ] && r=$(rt 256); [ "$r" -ge 994 ] && [ "$r" -le 997 ]'
# (g) the rung after a fallback dies before its first checkpoint: <checkpointDir> stays the first rung's (not set
# aside), so a resume of the same call continues from it, at its rung, rather than from the call's start
FAKE_DIE_EARLY=1 run 128,256,384; unset FAKE_DIE_EARLY
check "(g) rung 256 died: rc 143" '[ "$(cat $D/rc)" = 143 ]'
check "(g) <checkpointDir> is still the first rung's" '[ "$(cat $D/ck/rung)" = 128 ] && [ ! -e $D/ck.fallback-1-128 ]'
check "(g) the summary says it stays" 'grep -q "wrote none; $D/ck stays the first rung.s" $D/ck.fallback/summary.txt'
rm -f "$D/calls"; (cd "$D" && bash "$FB" --ladder 128,256,384 -- "$D/bin/sdpb" --sdpDir "$D/sdp" --outDir "$D/out" --checkpointDir "$D/ck" > "$D/log" 2>&1)
check "(g) the resume starts from its own checkpoint at its rung (128), then climbs" '[ "$(sed -n 1p $D/calls)" = "128 none" ] && [ "$(sed -n 2p $D/calls | cut -d" " -f1)" = 256 ] && [ "$(cat $D/ck/rung)" = 256 ]'
exit $fail
