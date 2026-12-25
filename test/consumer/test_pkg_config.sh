#!/bin/sh
# Builds test/consumer against an installed SDPB with pkg-config (waf installs
# write sdpb.pc) and runs it.
#   test/consumer/test_pkg_config.sh <SDPB prefix> <work dir> [MPI launcher...]
# Compiles pmp_to_sdp.cxx (also as a shared library), pmp_source.cxx,
# solve_sdp.cxx and each installed header on its own with mpicxx, then runs the
# installed pmp2sdp, pmp_to_sdp, pmp_source and solve_sdp on one process
# (pmp_source and solve_sdp also on 3) with the launcher (e.g. mpirun), or on
# one process directly if none is given. The SDPs of the first three must be the
# same, and solve_sdp must find the solution of its own. Writes pmp_to_sdp,
# libpmp_to_sdp.so, pmp_source, solve_sdp, sdp, source_* and reference in
# <work dir>.
set -eu
if [ $# -lt 2 ]; then
  sed -n '2,12p' "$0"
  exit 1
fi
mkdir -p "$2"
prefix=$(cd "$1" && pwd)
work=$(cd "$2" && pwd)
shift 2
consumer=$(cd "$(dirname "$0")" && pwd)
# Only SDPB's directory: sdpb.pc has the dependencies' flags itself
PKG_CONFIG_PATH=""
for libdir in lib lib64; do
  if [ -f "$prefix/$libdir/pkgconfig/sdpb.pc" ]; then
    PKG_CONFIG_PATH="$prefix/$libdir/pkgconfig"
  fi
done
if [ -z "$PKG_CONFIG_PATH" ]; then
  echo "test_pkg_config.sh: no sdpb.pc in $prefix/lib/pkgconfig or $prefix/lib64/pkgconfig" >&2
  exit 1
fi
export PKG_CONFIG_PATH
# sdpb.pc doesn't choose the C++ standard
cflags="-std=c++17 $(pkg-config --cflags sdpb)"
libs=$(pkg-config --libs sdpb)

rm -rf "$work/pmp_to_sdp" "$work/libpmp_to_sdp.so" "$work/pmp_source" \
  "$work/solve_sdp" "$work/sdp" "$work"/source_* "$work/reference"
cd "$prefix/include"
find sdpb -name '*.hxx' | sort | while read -r header; do
  printf '#include <%s>\n' "$header" \
    | mpicxx $cflags -x c++ -fsyntax-only - \
    || { echo "test_pkg_config.sh: $header doesn't compile on its own" >&2; exit 1; }
done
mpicxx $cflags "$consumer/pmp_to_sdp.cxx" -o "$work/pmp_to_sdp" $libs
mpicxx $cflags "$consumer/pmp_source.cxx" -o "$work/pmp_source" $libs
mpicxx $cflags "$consumer/solve_sdp.cxx" -o "$work/solve_sdp" $libs
# libsdpb is position-independent code: it links into shared libraries too, all
# of it (GNU ld; elsewhere only the objects that pmp_to_sdp needs)
whole=""
if [ "$(uname)" = Linux ]; then
  whole="-Wl,--whole-archive -lsdpb -Wl,--no-whole-archive"
fi
mpicxx $cflags -fPIC -shared "$consumer/pmp_to_sdp.cxx" -o "$work/libpmp_to_sdp.so" \
  $(pkg-config --libs-only-L sdpb) $whole $libs
pmp="$consumer/../data/end-to-end_tests/1d/input/pmp.json"
if [ $# -eq 0 ]; then
  "$prefix/bin/pmp2sdp" -i "$pmp" -o "$work/reference" -p 128 -f json -v 0
  "$work/pmp_to_sdp" "$work/sdp" "$work/reference"
  "$work/pmp_source" --work "$work/source_1" -o "$work/source_1/sdp" -p 128 \
    -f json -v 0 --reference "$work/reference"
  "$work/solve_sdp"
else
  "$@" -n 1 "$prefix/bin/pmp2sdp" -i "$pmp" -o "$work/reference" -p 128 -f json -v 0
  "$@" -n 1 "$work/pmp_to_sdp" "$work/sdp" "$work/reference"
  for processes in 1 3; do
    "$@" -n $processes "$work/pmp_source" --work "$work/source_$processes" \
      -o "$work/source_$processes/sdp" -p 128 -f json -v 0 \
      --reference "$work/reference"
    "$@" -n $processes "$work/solve_sdp"
  done
fi
