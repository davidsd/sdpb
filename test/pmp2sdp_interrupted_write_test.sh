#!/bin/bash
# pmp2sdp stopped while it writes. Programs that start pmp2sdp take an SDP at the output path as finished, so whenever it is
# stopped there must be no SDP there, or a whole one. And SIGTERM (Slurm's preemption) must end it, so that it does not write on
# beside a pmp2sdp that is started in its place.
# A preloaded library stops the write of an SDP in a working basis on one rank:
#   (a) by SIGKILL before the temporary directory is given the name of the output: no SDP;
#   (b) by SIGKILL after that: a whole SDP, in its working basis;
#   (c) the write done again after (a) gives the same files as one that was not stopped;
#   (d) by SIGTERM when the temporary directory is made: pmp2sdp ends at once, without an SDP;
#   control: without a signal the write finishes.
# usage: pmp2sdp_interrupted_write_test.sh <build dir> <source dir> <mpirun ...>   (e.g. ... mpiexec -n 1; exit 0 = pass)
set -u
BIN=$1 SRC=$2; shift 2; MPI=("$@")
PMP2SDP=$BIN/pmp2sdp
PMP=$SRC/test/data/end-to-end_tests/1d/input/pmp-all-sampling-fields.json
D=$(mktemp -d) || exit 1; trap 'rm -rf "$D"' EXIT
fail=0
check() { if [ "$1" = 0 ]; then echo "PASS $2"; else echo "FAIL $2"; fail=1; fi; }

cat > "$D/cut.c" <<'C'
/* Stops pmp2sdp at one moment of its write, chosen by CUT_AT:
     before_publish  SIGKILL before renaming <out>_temp to <out>
     after_publish   SIGKILL right after that rename
     sigterm_start   SIGTERM to itself once <out>_temp is made */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <signal.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
static int is_temp(const char *p) { size_t n = strlen(p); return n >= 5 && strcmp(p + n - 5, "_temp") == 0; }
static int cut_at(const char *what) { const char *c = getenv("CUT_AT"); return c && strcmp(c, what) == 0; }
int rename(const char *from, const char *to)
{
  int (*real)(const char *, const char *) = (int (*)(const char *, const char *))dlsym(RTLD_NEXT, "rename");
  if(is_temp(from) && cut_at("before_publish")) raise(SIGKILL);
  int r = real(from, to);
  if(r == 0 && is_temp(from) && cut_at("after_publish")) raise(SIGKILL);
  return r;
}
int mkdir(const char *path, mode_t mode)
{
  int (*real)(const char *, mode_t) = (int (*)(const char *, mode_t))dlsym(RTLD_NEXT, "mkdir");
  int r = real(path, mode);
  if(r == 0 && is_temp(path) && cut_at("sigterm_start")) raise(SIGTERM);
  return r;
}
C
cc -shared -fPIC -o "$D/cut.so" "$D/cut.c" -ldl || { echo "FAIL: cannot build the shim (cc)"; exit 1; }

write() {  # write OUT [CUT_AT]: one write in a working basis at 1024 bits
  local out=$1 cut=${2:-}
  if [ -n "$cut" ]; then
    CUT_AT=$cut LD_PRELOAD=$D/cut.so "${MPI[@]}" "$PMP2SDP" --precision 1024 --input "$PMP" --output "$out" \
      --workingBasisPrecision 1024 --verbosity debug > "$out.log" 2>&1
  else
    "${MPI[@]}" "$PMP2SDP" --precision 1024 --input "$PMP" --output "$out" --workingBasisPrecision 1024 --verbosity debug > "$out.log" 2>&1
  fi
}
same_sdp() {  # same_sdp A B: the files an SDP is read from, byte for byte (pmp_info.json and frame.json carry timings), and
              # control.json but its "command" line, which names the --output folder
  local f n=0
  for f in "$1"/block_data_* "$1"/block_info_* "$1"/objectives.json "$1"/frame/basis.txt "$1"/frame/normalization.json \
           "$1"/frame/DONE; do
    [ -f "$f" ] && cmp -s "$f" "$2/${f#"$1"/}" || return 1; n=$((n + 1))
  done
  [ -f "$1/control.json" ] && cmp -s <(grep -v '"command"' "$1/control.json") <(grep -v '"command"' "$2/control.json") && [ "$n" -ge 6 ]
}

mkdir -p "$D/whole"; write "$D/whole/sdp"; rc=$?
[ $rc = 0 ] && [ -f "$D/whole/sdp/frame/DONE" ]; check $? "control: an uncut write finishes with its working basis (rc $rc)"

# The passes that make the working basis and write the SDP share one input
[ "$(grep -c '\.read_pmp",' "$D/whole/sdp.profiling/profiling.0")" = 1 ]
check $? "a write in a working basis reads the PMP once"

mkdir -p "$D/a"; write "$D/a/sdp" before_publish; rc=$?
[ $rc != 0 ] && [ ! -e "$D/a/sdp" ]; check $? "(a) cut before the publishing rename: no SDP at --output (rc $rc)"
write "$D/a/sdp"; rc=$?
[ $rc = 0 ] && same_sdp "$D/a/sdp" "$D/whole/sdp"; check $? "(c) the write run again after the cut gives the uncut write's bytes (rc $rc)"

mkdir -p "$D/b"; write "$D/b/sdp" after_publish; rc=$?
[ $rc != 0 ] && [ -f "$D/b/sdp/frame/DONE" ] && same_sdp "$D/b/sdp" "$D/whole/sdp"
check $? "(b) cut right after the publishing rename: the SDP there is whole, working basis included (rc $rc)"

mkdir -p "$D/d"; t0=$SECONDS; write "$D/d/sdp" sigterm_start; rc=$?
[ $rc != 0 ] && [ ! -e "$D/d/sdp" ]; check $? "(d) SIGTERM as the write starts: pmp2sdp ends without an SDP (rc $rc, $((SECONDS - t0)) s)"

[ $fail = 0 ] && echo "pmp2sdp_interrupted_write: PASS" || echo "pmp2sdp_interrupted_write: FAIL"
exit $fail
