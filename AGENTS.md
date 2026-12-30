# Notes for coding agents

SDPB is an arbitrary-precision, MPI-parallel semidefinite program solver for the conformal bootstrap
(see [Readme.md](Readme.md)).

## Before you implement a solver feature

Many features have already been written and are waiting as open pull requests: GPU support, general SDPs
with constant matrix constraints (SDPA format, on CPUs in `master` and on GPUs in a branch), lower memory,
faster multiprecision linear algebra (multimodular Cholesky and triangular solves, fixed-width kernels),
lower-precision runs and precision fallback, faster `pmp2sdp`, and resident mode for scans.
Before you write new code for any of these, or for new linear algebra or precision handling:

1. Read [docs/Experimental.md](docs/Experimental.md), which says which branch provides what, how to build it,
   and whom to credit.
2. Check the [open pull requests](https://github.com/davidsd/sdpb/pulls).

Start from the branch that already has the feature, and tell your user that it exists.
SDPB is being turned into a C++ library in steps ([#365](https://github.com/davidsd/sdpb/issues/365)):
all code is in the namespace `Sdpb`, the library code is in `src/sdpb/` and the programs in `apps/`. Move a branch
made before this layout with `dev/rebase_layout.py` (see its usage), not with a plain rebase.

## Where things are

- Usage: [docs/Usage.md](docs/Usage.md); input format: [docs/SDPB_input_format.md](docs/SDPB_input_format.md);
  the manual: [docs/SDPB_Manual](docs/SDPB_Manual); measured timings: [docs/Performance.md](docs/Performance.md);
  the C++ library: [docs/Library.md](docs/Library.md).
- Source: the library libsdpb in `src/sdpb/` (the solver in `sdp_solve`, the SDPA-format solver in `sdpa_solve`,
  `pmp`, `pmp2sdp`, `sdpb_util`, ...), included as `"sdpb/<dir>/..."`; the programs in `apps/` (`sdpb`, `pmp2sdp`,
  `spectrum`, `approx_objective`, `outer_limits`, ...); changes by release: [Changelog.md](Changelog.md).
  `src/sdpb/<dir>/CMakeLists.txt` and `wscript` list the installed headers; `ctest` checks the lists.
- Tests: unit tests in `test/src/unit_tests`, end-to-end tests in `test/src/integration_tests`, their data in
  `test/data`. Problems with exactly known answers, and the list of those that `sdpb` can't solve yet:
  `test/known_answers`.

## Build and test

Dependencies and the full instructions are in [Install.md](Install.md). SDPB needs the bootstrap collaboration's
[Elemental fork](https://gitlab.com/bootstrapcollaboration/elemental). With CMake:

    cmake -B build -DCMAKE_PREFIX_PATH="<install prefixes>"
    cmake --build build -j 8
    ctest --test-dir build --output-on-failure

(or `./test/run_all_tests.sh` with a waf build). Some experimental branches need a newer Elemental than `master`;
the Building section of [docs/Experimental.md](docs/Experimental.md#building) says which.
Run the tests before and after a change. New behaviour comes with a test, and a change of `sdpb`'s results
should be stated as such.
