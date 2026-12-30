#!/usr/bin/env bash
# One scalar constraint. z = diag(1,2) z', y' = 3, y = 6.
# The starting point has zero primal and dual residuals and positive gap.
set -euo pipefail
ulimit -c 0
bin=$(realpath "${1:-build}")
dir=$(mktemp -d)
trap 'chmod -R u+w "$dir"; rm -rf "$dir"' EXIT
cd "$dir"
mkdir -p working/frame start
echo '{"num_blocks":1,"command":"frame-test","start_measure_blocks":[0]}' > working/control.json
echo '{"dim":1,"num_points":1}' > working/block_info_0.json
echo '{"normalization":["1","0"],"eliminated":0}' > working/normalization.json
cp working/normalization.json working/frame/
echo '{"Q_precision":512}' > working/frame/frame.json
printf 'functional_basis 2\n2 0\n0 1 0 1p0\n1 1 1 1p1\n' > working/frame/basis.txt
touch working/frame/DONE
echo '{"b":["1"],"constant":"0"}' > working/objectives.json
echo '{"B":[["1"]],"c":["4"],"bilinear_bases_even":[["1"]],"bilinear_bases_odd":[]}' > working/block_data_0.json
echo '[{"index":0,"startMeasureFactors":["4"]}]' > working/pmp_info.json
for name in x_0 X_matrix_0 Y_matrix_0; do printf '1 1\n1\n' > "start/$name.txt"; done
printf '1 1\n3\n' > start/y.txt
args=(--precision 512 --maxIterations 0 --findDualFeasible --writeSolution x,y,z,X,Y)
run() {
  "$bin/sdpb" "${args[@]}" "${@:5}" -s "$1" -i "$2" -o "$3" -c "$4" > "$3.log" 2>&1
  [[ -s "$3/out.json" && ! -e "$3/out.txt.tmp" ]]
  grep -q 'found dual feasible solution' "$3/out.txt"
}
run working start first ck
run working first second ck2
for out in first second; do
  awk 'END {exit NR != 2 || $1 != 3}' "$out/y_frame.txt"
  awk 'END {exit NR != 2 || $1 != 6}' "$out/y.txt"
  awk 'END {exit NR != 3 || $1 != 6}' "$out/z.txt"
done
echo 'Passed text restart in working coordinates'
# Reusing the output folder for a solve without a working basis clears the working files.
mkdir plain
cp working/{objectives,normalization,block_info_0,block_data_0}.json plain/
echo '{"num_blocks":1,"command":"plain"}' > plain/control.json
cp second/y_frame.txt before-y
cp second/z_frame.txt before-z
echo independent > second/y_frame.txt.0
run plain start second plain-ck
grep -qx independent second/y_frame.txt.0
cmp before-y second/y_frame.txt.1
cmp before-z second/z_frame.txt.0
[[ ! -e second/y_frame.txt && ! -e second/z_frame.txt ]]
echo 'Passed reuse of the output folder'

# In the original problem B=1/8, b=1/2, c=1. The factor of four
# changes x and X to 4 and Y to 1/4. Both constraints still hold.
echo '{"b":["0.5"],"constant":"0"}' > plain/objectives.json
echo '{"B":[["0.125"]],"c":["1"],"bilinear_bases_even":[["1"]],"bilinear_bases_odd":[]}' > plain/block_data_0.json
run plain ck/home home home-ck
grep -q 'Loading binary checkpoint' home.log
awk 'END {exit $1 != 4}' home/x_0.txt
awk 'END {exit $1 != 4}' home/X_matrix_0.txt
awk 'END {exit $1 != 0.25}' home/Y_matrix_0.txt
awk 'END {exit $1 != 6}' home/y.txt
echo 'Passed checkpoint in the original basis against the original problem'

# Older exports can be used as starts, but their parent is unknown.
cp -r ck legacy
sed -i '/"original_of":/d; /"processes":/d' legacy/home/checkpoint.json
run plain legacy/home resumed resumed-ck
grep -q 'Loading binary checkpoint' resumed.log
cmp home/y.txt resumed/y.txt
cp legacy/home/checkpoint.json before.json
if "$bin/sdpb" "${args[@]}" -s working -i start -o replaced -c legacy > legacy.log 2>&1; then
  exit 1
fi
grep -q 'Refusing to replace.*parent working checkpoint.*new checkpoint directory' legacy.log
cmp before.json legacy/home/checkpoint.json
[[ ! -e replaced/out.json ]]
echo 'Passed reading and protecting an older export'

# Retire a previous export even when its files cannot be deleted.
# A read-only directory can be renamed by its parent.
cp ck/home/checkpoint_1_0 original-rank
echo retained > ck/home/keep
if [[ $EUID != 0 ]]; then
  chmod a-w ck/home
fi
# An unanswered call leaves only a working checkpoint, including when
# a previous call wrote a checkpoint in the original basis to this directory.
"$bin/sdpb" --precision 512 --maxIterations 0 -s working -i start -c ck -o cut > cut.log 2>&1
grep -q 'maxIterations exceeded' cut/out.txt
[[ ! -e ck/home && -s ck/checkpoint.json && -s ck/home.old-1/keep ]]
cmp original-rank ck/home.old-1/checkpoint_1_0
# A failed change to the original basis must not publish the answer, even on reuse.
mv working/frame/basis.txt saved-basis
echo invalid > working/frame/basis.txt
if "$bin/sdpb" "${args[@]}" -s working -i start -o first -c failed-ck > failed.log 2>&1; then
  exit 1
fi
grep -q 'Expected functional_basis' failed.log
[[ ! -e first/out.txt && ! -e first/out.json ]]
mv saved-basis working/frame/basis.txt
echo 'Passed incomplete solution in a reused directory'
# What is needed at the end, except for the matrix, is read before the solve.
mv working/frame/frame.json saved-metadata
echo '{}' > working/frame/frame.json
if "$bin/sdpb" "${args[@]}" -s working -i start -o early -c early-ck > early.log 2>&1; then
  exit 1
fi
grep -q 'Invalid Q_precision' early.log
if grep -q 'Start solver iterations' early.log; then
  exit 1
fi
mv saved-metadata working/frame/frame.json
echo 'Passed unreadable metadata of the working basis'
# Faulty factors of the weights are an error, found before the solve.
for info in '[{"index":0}]' '[{"index":0,"startMeasureFactors":[]}]' '[{"index":0,"startMeasureFactors":["4"]'; do
  echo "$info" > working/pmp_info.json
  if "$bin/sdpb" "${args[@]}" -s working -i start -o faulty -c faulty-ck > faulty.log 2>&1; then
    exit 1
  fi
  if grep -q 'Start solver iterations' faulty.log; then
    exit 1
  fi
  [[ ! -e faulty-ck/home && ! -e faulty/out.json ]]
done
echo 'Passed cut solve, missing factors, short array and truncated metadata'
# An older SDP doesn't say which weights were changed. The solve says at its
# start that home/ will not be written, unless nobody asked for it.
cp working/control.json saved-control
echo '{"num_blocks":1,"command":"frame-test"}' > working/control.json
run working start older older-ck
[[ ! -e older-ck/home && -s older-ck/checkpoint.json ]]
awk '/will not be written/ {said = NR} /Start solver iterations/ {start = NR}
     END {exit !(said && start && said < start)}' older.log
run working start older older-ck --noFinalCheckpoint
if grep -q 'will not be written' older.log; then
  exit 1
fi
mv saved-control working/control.json
echo 'Passed SDP without the list of changed weights'
# home/ can't be written: an error, and no answer is published.
echo '[{"index":0,"startMeasureFactors":["4"]}]' > working/pmp_info.json
mkdir blocked-ck
echo 'not a folder' > blocked-ck/home
if "$bin/sdpb" "${args[@]}" -s working -i start -o blocked -c blocked-ck > blocked.log 2>&1; then
  exit 1
fi
grep -q 'Publishing the checkpoint in the original basis' blocked.log
[[ ! -e blocked/out.json && -s blocked-ck/checkpoint.json ]]
echo 'Passed failure to write home/'

for name in home home.new; do
  mkdir -p "guard-$name/$name"
  echo keep > "guard-$name/$name/marker"
  echo '{}' > "guard-$name/$name/checkpoint.json"
  if "$bin/sdpb" "${args[@]}" -s working -i start -o guard-out -c "guard-$name" > guard.log 2>&1; then
    exit 1
  fi
  grep -q 'Publishing the checkpoint in the original basis' guard.log
  [[ -s "guard-$name/$name/marker" && ! -e guard-out/out.json ]]
done
echo 'Passed preservation of unrelated checkpoint directories'
