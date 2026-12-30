# Unreleased

- Both programs refuse a working basis inconsistent with control.json.
- Require the precision of the Gram matrix promised by --workingBasisPrecision.

## ope_oracle

Test many sets of OPE coefficients against one SDP in memory. Label the
matrix of constants in the input and send one request per line. The oracle
keeps its last two binary generations across replies. See
[Testing OPE coefficients](docs/Usage.md#testing-ope-coefficients).

- Library callers must provide an explicit memory limit when the available byte count is unknown.
  Invalid, positive sub-byte and overflowing memory limits are rejected. Only zero means unlimited.

## sdpb

- `--searchDirectionPrecision=reduced` is the default. SDPB estimates the
  needed precision from the last step and measures the direction's error.
  To use all digits throughout, pass `--searchDirectionPrecision=full`.

- Protect the loaded start and retry destinations. An interrupted retry needs
  a fresh checkpoint directory. Check both temporary report paths before solving.
  Precision requests record the absolute path to the saved iterate.

- If the dual jump fails its objective test, SDPB still checks the primal jump.
- An SDP with contradictory normalization indices is refused.
- The solver preserves the previous iterate until replacement. Use a
  fresh output folder because starting a solve invalidates earlier reports.
- Before reporting a jump SDPB refines the point and checks positivity.
  For polynomial SDPs it checks the objective change due to the residuals
  and accounts for rounding when testing an optimum.
- Check the termination reason even on exit code 0. A solve can stop with
  `higher precision needed` or `initial point off-scale for this SDP`.
  See [retrying a solve](docs/Usage.md#retrying-a-solve-at-higher-precision).
- A binary checkpoint can cross process counts and precisions. SDPB checks
  the problem record at restart and refuses an incomplete text state.
  The time limit includes an estimate for writing the checkpoint.
- In C++ pass an in-memory warm start with `std::move`. The solver consumes
  the solution. Call `copy()` first to keep another copy.
- `approx_objective` checks the saved optimal point before using it.

- The threaded matrices serve both polynomial and SDPA input. SDPA mode
  can use the nonzero entries of the constraints directly to form its Schur
  complement.
- `approx_objective` factors the Schur complement at the saved solution.
  It shares those factors across the problems in one `--newSdp` list.
  The old factor files and `--writeSolverState` option are gone.

- SDPB now initializes MPI with thread support. Programs that start MPI before
  constructing `Sdpb::Environment` must supply at least `MPI_THREAD_SERIALIZED`.
- The converter and its library use the same `Sdpb::Environment`,
  `Sdpb::BigFloat` and `Sdpb::mpi::Comm` as the solver. Elemental is
  still needed for spectrum and for the tests. See [Library](docs/Library.md).
- The converter writes each block as it is converted. It keeps an existing
  SDP in place until the replacement is ready.
- The solver computes with its own matrices in place of Elemental's, see
  [src/sdpb/matrix](src/sdpb/matrix/Readme.md). It needs
  [oneTBB](https://github.com/uxlfoundation/oneTBB). `--precision` can be at most
  1728 bits.

### Fewer iterations

- After the corrector phase, SDPB tries a centrality correction to take
  longer steps. The default `--stepLengthReduction` increases from 0.7 to
  0.9. If a previously successful solve asks for more precision or the steps
  shrink repeatedly, try `--stepLengthReduction=0.7`.
- SDPA problems now use separate primal and dual step lengths even when both
  points are feasible. Previously the shorter length applied to both.

### Launch and checkpoints

- If one process cannot write or read its checkpoint file, all processes throw the
  same error. This matters to programs that catch the errors of `solve()`.
- **`sdpb` now runs one process per socket, with threads,** instead of one process per
  core. See [Usage](docs/Usage.md#running-sdpb) for the commands. With multiple processes
  each needs at least two processors.
- `--procGranularity` and `--maxSharedMemory` are obsolete and have no effect.
  See `--maxMemory` below.
- Binary checkpoints of SDPB 3.1.0 and earlier can't be read. SDPB stops and says so.
  To go on from one, load it with that version, write a text checkpoint
  (`--writeSolution=x,y,X,Y`), and pass its folder with `--initialCheckpointDir` and
  a new folder with `--checkpointDir`.
- `sdpb` reads an SDP that was written with a higher precision than its own.
- `sdpb` computes with whole 64-bit words, so it can be more accurate than
  `--precision` asks for.
- The block costs come from the sizes of the blocks alone. `sdpb` makes no timing
  run and doesn't read or write `block_timings`.
- `sdpb --version` shows the compiler but no longer lists Elemental. The profile of `--verbosity debug` has no timers for
  single blocks.

### SDPA solver

`sdpb` can now solve general (non-polynomial) semidefinite programs in SDPA format: pass a `.dat`, `.dat-s`, `.dat.gz` or `.dat-s.gz` file to `--sdpDir`.
SDPB also reads an extension of the format: a comment line `"sdpb.objectiveConst <value>"` adds a constant to the objective.
For SDPA problems, `--writeSolution` accepts `x`, `X` and `Y`; the default is `x`.
See [Solving SDPA problems](docs/Usage.md#solving-sdpa-problems) for details.

Note that the SDPA solver is currently slower than [sdpa-gmp-omp](https://github.com/Canonical111/sdpa-gmp-omp) and uses more memory.
For problems that fit on a single node, we recommend sdpa-gmp-omp.

### out.json

SDPB now writes its results also to `out.json`, a format for scripts: the terminate reason as a fixed name (e.g. `"PrimalDualOptimal"`) and as text, the objectives and errors at full precision (for SDPB problems also the two parts of `primalError`, `P-err` and `p-err` in the log), the runtime, start and end times, SDPB version, command line, number of MPI processes and nodes, and peak memory (RSS) per process and per node.
SDPB removes `out.json` when it starts and writes it after all other outputs, so its presence means that the run finished.
`out.txt` is still written, with the same contents as before.
`spectrum` reads `dualityGap` from `out.json`, or from `out.txt` if there is no `out.json` or `out.txt` is newer.
See [Results](docs/Usage.md#results) and [#289](https://github.com/davidsd/sdpb/issues/289).

### Performance

- Faster reduction of Q (and of S in the SDPA solver) across nodes: each pass of the reduction now visits only the elements of Q owned by one rank, instead of all elements. The saving grows with the number of nodes, e.g. 12.0 s → 1.8 s per iteration for this step on 10 nodes. The results are bitwise identical. See [#303](https://github.com/davidsd/sdpb/pull/303).

### Memory limits

- New option `--maxMemory`: how much memory `sdpb` keeps for reuse on each node, 70% of `MemAvailable` by default. With less memory it factors fewer blocks of the Schur complement at the same time. A problem that needs more than the limit gets it.
- SDPB prints an estimate of the memory that a node needs, and warns if it is above the limit.
- `--verbosity debug` prints the memory of the SDP and of the solver's state, `--verbosity trace` that of each matrix.
- Below `--verbosity debug`, memory use no longer grows with the number of iterations. SDPB programs kept every timer they started for the profile, which they write only at `--verbosity debug`. In `sdpb` (and `outer_limits`) this grew every iteration, by several GB per node on large, long runs. See [#308](https://github.com/davidsd/sdpb/pull/308).

### z.txt

Fixed precision loss in `z.txt`. The component of z eliminated by the normalization (the one with the largest |n_k|) was formed and printed at SDPB's precision, so when z is large (e.g. after a dual feasible jump at low precision) the written z could have n·z far from 1.
Now it is formed from the written values of the other components at a higher precision, so that the written z satisfies n·z = 1 to SDPB's precision. This component has more digits than the others. SDPB checks n·z of the written file and prints a warning if the check fails.

See [#331](https://github.com/davidsd/sdpb/pull/331).

## pmp2sdp

- Choose interpolation points with `--encodingPoints` and a functional basis
  with `--workingBasisPrecision` independently. Either can improve conditioning.
  For feasibility problems `--startMeasureExponent` sets the initial scales.
  The converter checks cancellation at every point and in every component.
- Recomputing a basis can change its last digits. Use `--workingBasisFrom`
  to retain it for restarts. The converter and solver check the matrix
  against its recorded identifier. The final checkpoint can also contain a
  [restart in the original basis](docs/Usage.md#checkpoints) under `home/`.
- `--reuseSdp` takes blocks from an existing directory. Name all changed
  files with `--replaceInput`. Older conversions without the normalization
  identifier require a full conversion before [reuse](docs/Usage.md#reusing-blocks-of-another-sdp).

The converter writes one block at a time. Processes sharing a large block
evaluate its polynomials together. The converter checks output paths and
prepares the new SDP before removing the previous output. An interruption
between removal and the final rename can leave the destination missing.
Use a fresh output path to retain the old SDP.

Library callers use `Sdpb::Environment`, `BigFloat` and `mpi::Comm`. The
installed library can convert a PMP without Elemental. The in-memory converter
now preserves constant objectives exactly when eliminating a component.

The `pvm2sdp` and `sdp2input` executables have been removed. Use `pmp2sdp` to convert XML polynomial vector matrices.

A constraint of a PMP in JSON can have a `"label"`, for example its symmetry sector. `pmp2sdp` keeps it in `pmp_info.json`, so that the blocks of a constraint can be found there.

Added pmp2sdp option `--maxNumPoles` and pmp.json field `"maxNumPoles"`.

When `maxNumPoles` is specified (globally or for a single SDP block), pmp2sdp creates `reducedPrefactor` from `prefactor` by keeping up to `maxNumPoles` rightmost poles.   



See [#294](https://github.com/davidsd/sdpb/pull/294).

## Sample points

Fixed precision loss in sample points computed by pmp2sdp (and thus in sample scalings and bilinear bases):
- Prefactor with a pole at zero: some points had only half of the correct digits.
- Prefactor without poles: all points had only half of the correct digits.
- Prefactor with a small pole p (e.g. p=-1e-9): the first point (~|p|) lost up to ~20 bits.
- Poles slightly above the small pole threshold `1e-10` (e.g. two poles at -1.5e-10): the first point (~2.6e-11) was replaced by `1e-10`.

Same fixes in `mathematica/SDPB.m`. Also, `getSamplePoints` no longer fails for small poles (e.g. p=-1e-5), and counts small poles in the same way as pmp2sdp (`Abs[p]<=smallPoleThreshold`).

## spectrum

Updated output format: lambda is now an array of eigenvectors instead of a single eigenvector, e.g.:
`"lambda": ["0","2","10"]` becomes `"lambda": [["0","2","10"]]`.
Spectrum can find several eigenvectors for higher-rank OPE matrices.

- New option `--minEigenvalueRatio`: When computing lambda, keep only eigenvalues (and the corresponding eigenvectors of OPE matrix) larger than `minEigenvalueRatio * max(eigenvalues)`. By default, `--minEigenvalueRatio=sqrt(dualityGap)`.
To filter out numerical noise, set this value somewhat higher than `dualityGap` of your SDPB solution.
- New option `--minZeroDistance`: Minimal distance between the zeros. Several zeros within a shorter distance from each other will be replaced with their arithmetic mean.
- Added default value: `--threshold=sqrt(dualityGap)`.

See [#297](https://github.com/davidsd/sdpb/pull/297) for details.

## outer_limits

This program is removed. To run it, use SDPB 3.1.0.
Its input is still written by `pmp2functions`.

## Bugfixes

- Fix [#277](https://github.com/davidsd/sdpb/issues/277) SDPB throws an error if the solver exits after a single iteration
- Fix [#295](https://github.com/davidsd/sdpb/issues/295) Hot-starting from a sister-point checkpoint crashes mid-iteration with `vector::_M_range_check 9 >= 5`
- Fix [#287](https://github.com/davidsd/sdpb/issues/287) spectrum: computing lambda fails when `reducedPrefactor=inf` 
- Fix [#281](https://github.com/davidsd/sdpb/issues/281) Excessive memory usage after timing run
- A binary checkpoint that was written with another precision gives an error. Before, `sdpb` crashed.
- `--initialCheckpointDir` and `--checkpointDir` can name the same directory in two ways, e.g. `./ck` and `ck`. Before, `sdpb` stopped with "cannot copy file: File exists".
- `pmp2sdp` no longer warns that `prefactor` is not specified for every block that has a `reducedPrefactor`, only if it is really missing.
- The JSON schema of the PMP input, `docs/json_schema/pmp_schema.json`, is valid JSON. Two closing braces were missing.
- XML input: a `polynomialVectorMatrix` without `<rows>` or `<cols>`, or with a number of elements that doesn't match them, gives an error. Before, it took the missing number from the previous matrix in the file, so that its polynomials were read in the wrong places or past the end.
- `pmp2sdp` replaces its `--output` only if that is empty, an SDP (it has a `control.json`) or what a stopped run has left of one, and never the current directory or one that contains it. Before, it deleted whatever was there, e.g. all files in the current directory for `--output .`. An output path that ends with `/` or `/.` works.
- `control.json` of `pmp2sdp` is valid JSON also if the command line contains a quotation mark, a backslash or a control character.
- The output of `approx_objective` is valid JSON also if the path of the new SDP contains such a character.
- `block_name` in `iterations.json` is right also when the block with the largest condition number is a block of Y: `Y_cholesky.block_...`. Before, it was written as `X_cholesky.block_...`.
- An objective proportional to the normalization now gives an exactly zero objective vector in the SDP, even when the constant needs rounding.
- In a problem without an objective, `--detectPrimalFeasibleJump` ends the solve only once the primal objective is below the dual objective. Only then does a solution of the primal equations show that there is no functional. Before, SDPB could report a primal feasible jump ("allowed") for a problem that has a functional: for a y between 1 and 100, at the first step. The same holds for `--detectDualFeasibleJump` if c = 0: the dual objective has to exceed the primal objective.

## Other improvements

- All C++ code is in `namespace Sdpb` (`Sdpb::Sdpa` for the SDPA solver), the first step to using SDPB as a library. The macros that headers define have the prefix `SDPB_` (`SDPB_ASSERT`, `SDPB_ASSERT_EQUAL`, `SDPB_RUNTIME_ERROR`, `SDPB_PRINT_WARNING`, ...). `.clang-format` no longer indents namespace bodies. The change was made by `dev/namespace_sdpb.py`; move branches made before it onto it with `dev/rebase_namespace.sh` rather than with a plain rebase.
- SDPB can be used as a C++ library: `cmake --install` and `./waf install` also install the static library `libsdpb` (about 200 MB with debug information) and its headers (`include/sdpb/`), with a CMake package (`find_package(SDPB)`, target `SDPB::sdpb`) and a pkg-config file (`sdpb.pc`, waf). To install only the programs, use `-DSDPB_INSTALL_LIBRARY=OFF` or `./waf configure --no-install-library`. `ctest` also tests the install (`cmake_package`, `installed_headers`). See [Using SDPB as a library](Install.md#using-sdpb-as-a-library).
- The source tree is reorganized: the library code is in `src/sdpb/` (`src/sdpb/pmp`, `src/sdpb/sdp_solve`, ...), the programs in `apps/` (`apps/sdpb`, `apps/pmp2sdp`, ...), and `#include` paths start from `src/`, e.g. `"sdpb/pmp/Polynomial_Matrix_Program.hxx"`. The six library parts are built as one library (CMake target `sdpb_lib`, `build/libsdpb.a`), which replaces their CMake targets and static libraries. The move was made by `dev/layout_sdpb.py`; move branches made before it onto it with `dev/rebase_layout.py` rather than with a plain rebase.
- libsdpb converts polynomial matrix programs as `pmp2sdp` does, from inputs that your program provides ([#365](https://github.com/davidsd/sdpb/issues/365)): files in a format of your own, or blocks made in memory. `pmp2sdp()` (`sdpb/pmp2sdp/pmp2sdp.hxx`) reads, converts and writes the SDP; each input is a `PMP_Source` (`sdpb/pmp_read/PMP_Source.hxx`). See [docs/Library.md](docs/Library.md#converting-a-pmp-from-your-own-input). `pmp2sdp`'s options and output are unchanged; an error while reading an input file is now reported as `Error when reading <file>: ...` (with the number of the block, for an error in one), a vector of polynomials that is not as long as the objective is reported with its file and block, and the other errors of the reader say "the input" instead of "input file(s)". The same holds for `pmp2functions`, which reads its input with the same code.
- libsdpb solves SDPs as `sdpb` does and returns the solution in memory ([#365](https://github.com/davidsd/sdpb/issues/365)): `solve()` (`sdpb/solve/solve.hxx`), also for an SDP in memory (`SDP_Source`), and starting from the solution of another solve. `Sdpa::solve()` does the same for SDPA files. See [docs/Library.md](docs/Library.md#solving-an-sdp). `sdpb`'s options and output are unchanged, but it now refuses an SDP whose normalization is all zeros (`pmp2sdp` can't write one).
- SIGTERM now stops all programs. Before, only the solver in `sdpb` and `outer_limits` stopped at it, and the other programs ignored it. `sdpb` still writes its checkpoint and results first.
- The Docker image contains the licenses of SDPB, MPSolve, FLINT, Elemental, METIS and RapidJSON (`/usr/local/share/licenses/`). `sdpb` doesn't link to MPSolve anymore, only `spectrum` does. See [License](Readme.md#license).

# Version 3.1.0

## New features

### pmp2sdp

New sampling algorithm (see https://arxiv.org/abs/2509.14307 and [#255](https://github.com/davidsd/sdpb/pull/255) for details):
- Choose sample points to minimize interpolation errors on the positive real line, and choose bilinear bases consistent with the choice of sample points and sample scalings. This leads to lower condition numbers (i.e. lower `--precision` required) and better accuracy.
- Allow to downsample the PMP by specifying `"reducedPrefactor"` (or `"reducedSamplePoints"` and `"reducedSampleScalings"`) in pmp.json. Reduced prefactor has fewer poles than the original one, which means fewer sample points.

Changes in [pmp.json schema](https://github.com/davidsd/sdpb/blob/ac2772797520ae4673c7598c85f9f8857733a0d4/docs/json_schema/pmp_schema.json):
- Added optional fields: `"reducedPrefactor"`, `"reducedSamplePoints"` and `"reducedSampleScalings"`
- Optional field `"bilinearBasis"` is made obsolete and replaced with `"bilinearBasis_0"` and `"bilinearBasis_1"`. If `"bilinearBasis"` is specified, it is used for both `"bilinearBasis_0"` and `"bilinearBasis_1"`.
- `"DampedRational"` is renamed to `"prefactor"`. Old name is left for backward compatibility.

`pmp2sdp` now also writes `sdp/pmp_info.json`, containing `block_path`, `prefactor`, `reducedPrefactor`, `samplePoints`, `sampleScalings`, `reducedSampleScalings`. This information (in particular sample points) can be used to plot `c - B.y`. See [#256](https://github.com/davidsd/sdpb/pull/256).

### sdpb
- `sdpb` prints the functional `c - B.y` to `out/c_minus_By/c_minus_By.json`. It can be used e.g. for computing spectrum. See [#256](https://github.com/davidsd/sdpb/pull/256).

### spectrum

`spectrum` is rewritten to use a new algorithm and interface.
**NB**: it now requires input files `pmp_info.json` and `c_minus_By.json`, and thus is incompatible with SDPB 3.0.0 and older versions.

See details in [#274](https://github.com/davidsd/sdpb/issues/274).

#### New algorithm 

Find minima of a polynomial `det (c-B.y)` using [MPSolve](https://github.com/robol/MPSolve). This makes finding zeros faster and more reliable than an old custom mesh algorithm.

#### Updated command-line options

Changed spectrum command-line options (call `spectrum --help` for details):
- Instead of PMP file `--input path/to/pmp.nsv`, you should provide `--pmpInfo path/to/sdp/pmp_info.json`
- If `--lambda=false`, you may omit `--solution` and specify only `--cMinusBy` (Path to `c_minus_By.json` with the block vector `(c - B.y)`)
- Added option `--maxZero` to ignore zeros that are too large. `--maxZero 0` means no limit.
- `--meshThreshold` is marked is obsolete.

## Bugfixes

- spectrum: Fix incorrect lambda computations for matrices 3x3 and larger [#267](https://github.com/davidsd/sdpb/pull/267).
- spectrum: Find isolated zeros [#153](https://github.com/davidsd/sdpb/issues/153). 
- Fix [#282](https://github.com/davidsd/sdpb/pull/282) Deleting too many zeros in DampedRational in SDPB.m [#283](https://github.com/davidsd/sdpb/pull/283).
- Fix [#258](https://github.com/davidsd/sdpb/pull/258) BigInt_Shared_Memory_Syrk_Context::restore_and_reduce() fails due to inconsistent output split factors (introduced in 3.0.0) [#259](https://github.com/davidsd/sdpb/pull/259).
- Fix [#251](https://github.com/davidsd/sdpb/pull/251) pmp2sdp fails for 2 input files with objectives when running on 1 core [#252](https://github.com/davidsd/sdpb/pull/252).

## Other improvements

- Fix compilation for FLINT 3.2+ [#244](https://github.com/davidsd/sdpb/pull/244)
- Fix compilation for Boost 1.88+ [#279](https://github.com/davidsd/sdpb/pull/279)
- Other compilation fixes [#246](https://github.com/davidsd/sdpb/pull/246), [#247](https://github.com/davidsd/sdpb/pull/247), [#278](https://github.com/davidsd/sdpb/pull/278)
- Find dependencies paths via pkg-config [#243](https://github.com/davidsd/sdpb/pull/243)
- Print versions for all libraries [#241](https://github.com/davidsd/sdpb/pull/241)
- Improved logging

## New dependencies

- [MPSolve](https://github.com/robol/MPSolve) (3.2.2 or later)

See https://github.com/davidsd/sdpb/releases/tag/3.1.0 for the full changelog.


# Version 3.0.0

### Optimizations:

Implemented new distributed matrix multiplication algorithm for calculating Q matrix.
It employs MPI shared windows, Chinese Remainder Theorem, [FLINT](https://flintlib.org/) and BLAS libraries.

Our benchmarks for large SDPB problems demonstrated more than **~2.5x** overall program speedup and much better performance scaling with increasing number of CPUs and nodes, as compared to the 2.7.0 release.
In addition, improved RAM usage in the new algorithm now allows to solve even larger problems where Q matrix does not fit into single node memory.

See [#142](https://github.com/davidsd/sdpb/pull/142), [#212](https://github.com/davidsd/sdpb/pull/212).

### New features:

- New option `--maxSharedMemory` allowing to reduce memory usage in the new matrix multiplication algorithm. If the limit is not set, it is calculated automatically. See [#209](https://github.com/davidsd/sdpb/pull/209), [#229](https://github.com/davidsd/sdpb/pull/229).
- Added new `--verbosity trace` level. See [#230](https://github.com/davidsd/sdpb/pull/230).

### Other improvements:

- Print iterations data and condition numbers to `iterations.json` in the output folder. See [#228](https://github.com/davidsd/sdpb/pull/228), [#231](https://github.com/davidsd/sdpb/pull/231), [#232](https://github.com/davidsd/sdpb/pull/232).
- In debug mode, write profiling data for both timing run and actual run, see [#215](https://github.com/davidsd/sdpb/pull/215).
- In debug mode, print maximal memory usage [#231](https://github.com/davidsd/sdpb/pull/231).
- Graceful exit on SIGTERM, see [#208](https://github.com/davidsd/sdpb/pull/208).
- Build multiplatform Docker image (AMD64+ARM64) on CircleCI, see [#225](https://github.com/davidsd/sdpb/pull/225).


### New dependencies:

- [FLINT](https://flintlib.org/) library
- CBLAS implementation, e.g. [OpenBLAS](https://www.openblas.net/)

See https://github.com/davidsd/sdpb/releases/tag/3.0.0 for the full changelog.

# Version 2.7.0

### Breaking changes:

- New executable `pmp2sdp` instead of separate `sdp2input` and `pvm2sdp`. Reads Polynomial Matrix Programs in JSON, Mathematica, or XML formats. We recommend using JSON since it is more compact, efficient and universal than Mathematica or XML.
See [#181](https://github.com/davidsd/sdpb/pull/181), [#184](https://github.com/davidsd/sdpb/pull/184). 
Example:
```
pmp2sdp --precision 768 --input in/pmp.json --output out/sdp --verbosity regular
```
By default, `pmp2sdp` writes sdp to plain directory (as in 2.4.0 and earlier). Run it with `--zip` flag to write to zip archive instead (as in 2.5.0 - 2.6.1).
Note that writing to zip can be slow for large problems, see plots in [#176](https://github.com/davidsd/sdpb/pull/176).

`sdp2input` and `pvm2sdp` are deprecated and will be removed in future versions.


- `sdpb` option `--procsPerNode` is deprecated and will be removed in future versions. Now MPI configuration is determined automatically. See [#169](https://github.com/davidsd/sdpb/pull/169).
- Mathematica script [SDPB.m](mathematica/SDPB.m) now writes PMP in JSON format instead of XML. Use `WritePmpJson` (or its alias `WriteBootstrapSDP`) function. `WritePmpXml` is left for backward compatibility.
**NB:** you should also change PMP file extension from `.xml` to `.json` in your Mathematica scripts.
Using JSON instead of XML results in ~x2 speedup when running [Bootstrap2dExample.m](mathematica/Bootstrap2dExample.m) script. See [#199](https://github.com/davidsd/sdpb/pull/199).

### New features:
- Added `sdpb` option `--writeSolution=z`. Restores the vector `z` (see [SDPB Manual](docs/SDPB_Manual/SDPB-Manual.pdf), eq. 3.1) from the vector `y` (eq. 2.2) and `sdp/normalization.json`, and writes it to `out/z.txt`.
See [#191](https://github.com/davidsd/sdpb/pull/191).
- Added new field `"block_path"` to `spectrum` JSON output. For each block, `"block_path"` contains its path from the PMP input. See [#190](https://github.com/davidsd/sdpb/pull/190).
- Added optional fields to `pmp.json` format: `"samplePoints"`, `"sampleScalings"` and `"bilinearBasis"`, same as in the old XML format.
See [#199](https://github.com/davidsd/sdpb/pull/199).

### Other improvements:
- Optimized IO and RAM usage when reading big SDP blocks, see [#167](https://github.com/davidsd/sdpb/pull/167).
- Optimized reading and writing for `pmp2sdp`, got order-of-magnitude speedup.
See [#176](https://github.com/davidsd/sdpb/pull/176) and [#181](https://github.com/davidsd/sdpb/pull/181).
- Fix undefined behaviour (sometimes leading to SEGFAULT) when reading PMP with a prefactor containing duplicate poles. See [#195](https://github.com/davidsd/sdpb/pull/195).
- Fix incorrect block mapping for cyclic MPI job distribution across nodes, see [#170](https://github.com/davidsd/sdpb/pull/170).
- Print number of MPI processes and nodes, print SDP dimensions and number of blocks. See [#169](https://github.com/davidsd/sdpb/pull/169).
- Print source code location and stacktrace for exceptions, see [#180](https://github.com/davidsd/sdpb/pull/180) and [#198](https://github.com/davidsd/sdpb/pull/198).
- Rewrote Section 3 of [SDPB Manual](docs/SDPB_Manual/SDPB-Manual.pdf), see [#199](https://github.com/davidsd/sdpb/pull/199).
- Internal improvements: new macros `RUNTIME_ERROR`, `ASSERT`, `ASSERT_EQUAL` and `DEBUG_STRING`, new JSON parser, better GMP<->MPFR conversion, fix compiler warnings, refactor integration tests.
See [#180](https://github.com/davidsd/sdpb/pull/180), [#189](https://github.com/davidsd/sdpb/pull/189), [#196](https://github.com/davidsd/sdpb/pull/196), [#197](https://github.com/davidsd/sdpb/pull/197).

See https://github.com/davidsd/sdpb/releases/tag/2.7.0 for the full changelog.

# Version 2.6.1

- Fixed major memory leak in binary SDP deserialization. See [#160](https://github.com/davidsd/sdpb/pull/160).
- Improve debug mode output: print `MemUsed` and `MemTotal` for each node, print `max MemUsed` at the end,
  disable `proc/self/statm`. See [#161](https://github.com/davidsd/sdpb/pull/161).
- Refactoring: moved common headers to `sdpb_util`, simplified include paths.
  See [#157](https://github.com/davidsd/sdpb/pull/157).
- Updated installations
  for [BU](docs/site_installs/Boston.md), [Caltech](docs/site_installs/Caltech.md), [Expanse](docs/site_installs/Expanse.md), [Harvard](docs/site_installs/Harvard.md),
  and [Imperial College](docs/site_installs/Imperial.md) clusters, with example scripts.

See https://github.com/davidsd/sdpb/releases/tag/2.6.1 for the full changelog.

# Version 2.6.0

- New **INCOMPATIBLE** format for sdp.zip.
  Instead of a single `block_XXX.json` file now we use `block_info_XXX.json` and `block_data_XXX.json` (
  or `block_data_XXX.bin`), see [SDPB_input_format.md](docs/SDPB_input_format.md).
  See [#114](https://github.com/davidsd/sdpb/pull/114).

- Compact binary format instead of JSON for `block_data_XXX` in sdp.zip.
  When generating sdp.zip by `sdp2input` or `pvm2sdp`, you can use optional command-line argument to choose between
  binary and JSON formats:

```
sdp2input --outputFormat FORMAT
pvm2sdp FORMAT PRECISION INPUT... OUTPUT
```

where `FORMAT` is either `bin` (used by default) or `json`.
We recommend using the new binary format since it is more compact and efficient.
See [#114](https://github.com/davidsd/sdpb/pull/114), [#128](https://github.com/davidsd/sdpb/pull/128), [#119](https://github.com/davidsd/sdpb/pull/119), [#149](https://github.com/davidsd/sdpb/pull/149).

- New lightweight Docker image does not contain `scalar_blocks` and `blocks_3d` anymore.
  Separate images for
  [sdpb](https://hub.docker.com/r/bootstrapcollaboration/sdpb/tags),
  [scalar_blocks](https://hub.docker.com/r/bootstrapcollaboration/scalar_blocks/tags)
  and [blocks_3d](https://hub.docker.com/r/bootstrapcollaboration/blocks_3d/tags)
  are now uploaded to https://hub.docker.com/u/bootstrapcollaboration.
  See [#130](https://github.com/davidsd/sdpb/pull/130).

- CI/CD pipelines on [CircleCI](https://app.circleci.com/pipelines/github/davidsd/sdpb).
  Tests are run for each `git push` to the repo and for each pull request.
  Docker images for the `master` branch and for each release starting from 2.6.0
  are uploaded to [Docker Hub](https://hub.docker.com/r/bootstrapcollaboration/sdpb/tags) automatically.
  See [#133](https://github.com/davidsd/sdpb/pull/133),
  [#136](https://github.com/davidsd/sdpb/pull/136).

- Tests are reorganized and rewritten from shell scripts to C++ [Catch2](https://github.com/catchorg/Catch2) framework.
  Added unit tests and realistic end-to-end tests.
  See [#91](https://github.com/davidsd/sdpb/pull/91),
  [#102](https://github.com/davidsd/sdpb/pull/102),
  [#109](https://github.com/davidsd/sdpb/pull/109),
  [#119](https://github.com/davidsd/sdpb/pull/119).

- Switched from C++14 to C++17.
  See [#118](https://github.com/davidsd/sdpb/pull/118),
  [#121](https://github.com/davidsd/sdpb/pull/121).

- Updated installations
  for [BU](docs/site_installs/Boston.md), [Caltech](docs/site_installs/Caltech.md), [Expanse](docs/site_installs/Expanse.md), [Harvard](docs/site_installs/Harvard.md),
  and [Imperial College](docs/site_installs/Imperial.md) clusters, with example scripts.
- Added [Apple MacBook](docs/site_installs/Apple_MacBook.md) installation instructions.

See https://github.com/davidsd/sdpb/releases/tag/2.6.0 for the full changelog.

# Version 2.5.1

## outer_limits

- Treat the behavior near zero with special care.  This means that
  input files now need to specify `epsilon_value` in addition to
  `infinity_value`.

- Added the `--meshThreshold` option to customize how finely the
  mesh is divided when searching for negative regions.

- Added the `--useSVD` option to control whether to regularize the
.  problem with an SVD.

- Added the `sdp2functions` and `pvm2functions` programs to convert
  JSON and XML input files to the format that `outer_limits` expects.

- Fix an uninitialized matrix bug.

- Increase the maximum number of allowed SVD iterations because we are
  working at high precision.

## spectrum

- Initial release.

# Version 2.5.0

## sdp2input & pvm2sdp

- Uses a new, **INCOMPATIBLE** JSON-based format for writing output.
  The output is written as a single zip file, with entries that are
  each zip files.  This reduces problems with running out of inodes on
  some filesystems.  The zip format also transparently catches file
  corruption.  The format is documented in
  [SDPB_input_format.md](docs/SDPB_input_format.md).

- Mathematica polynomial input can now handle a plain 'x' as a
  polynomial term, rather than requiring '1.0*x'.

## sdp2input

- Fixed a bug causing incorrect results when poles are closer together
  than 1e-2.

- Significantly reduced memory use when using multiple cores

## sdpb

- Uses the new incompatible json-based format from pvm2sdp and sdp2input.

- Can read input as a directory or a wide variety of archive formats
  (e.g. zip, tar, 7z).  This requires a new dependency on the
  libarchive library.

- Added the options --minPrimalStep and --minDualStep as stopping conditions.

- Clean up output by only printing the Block Grid Mapping when verbosity=2.

## outer_limits

- Initial release.

## approx_objective

- Initial release.

# Version 2.4.0

## sdpb

- Made checkpointing more robust.  This required a modification to the
  checkpoint format.  Old checkpoints can still be read in, but new
  checkpoints will be written out in the new format.  Old checkpoints
  will not be automatically deleted.

- Better handle errors when reading blocks.  SDPB now gives
  informative error messages instead of inscrutable MPI crash reports.

## sdp2input

- Added support for JSON input and removed support for XML input.
  Mathematica input is still supported.  As a result,
  [RapidJSON](http://rapidjson.org/) is now a build requirement.

# Version 2.3.1

## sdpb

- Fixed a race condition when performing a timing run that caused
  incorrect answers.

- Fixed leaks of MPI communicators SDPB and Elemental that caused
  crashes when running long jobs with Intel's MPI.

## sdp2input

- Fixed a corner case when reading Mathematica files that do not have
  precision markers.

# Version 2.3.0

## sdpb

- Replaced the option --writeMatrices with a more general option
  --writeSolution.  This enables fine grained control over which output
  files to write.

- Changed the default for --maxRuntime to effectively infinite (2^63
  seconds)

- Use matrix size as a heuristic when allocating cores for a timing
  run.  This significantly decreases memory used during the timing
  run, making it more comparable to the regular solver run.

- Write fewer files when there are constant constraints.

- Fix a corner case when running a small problem on many cores

## pvm2sdp

- Implemented a better check for bad elements when reading in data.
  This also happened to speed it up by about 15%.

- No longer needlessly promote constant constraints to linear
  constraints.

# Version 2.2.0

## sdpb

- Fixed some race conditions when writing files and running on large
  numbers of cores.

- Added a number of checks for errors when reading and writing files.
  This required modifying the text checkpoints format to include a
  newline at the end, so text checkpoint written with older versions
  of SDPB will not load with this new version.  Binary checkpoints are
  unaffected and will continue to work.

- Require a valid checkpoint if the initialCheckpointDir option is set.

# Version 2.1.3

## sdpb

- Fixed a bug in load balancing that caused jobs to crash on some
  machines.

- Made some very, very small problems run faster.

## pvm2sdp

- Added the ability to read lists of input files from a file.

## sdp2input

- Added the ability to read lists of input files from a file.

- Significantly reduced memory use for runs with many cores.

# Version 2.1.2

## sdpb

- Significantly reduced memory use for large runs with many cores.

# Version 2.1.1

## sdpb

- Fixed a bug that was erroneously rejecting options in parameter
  files.

# Version 2.1.0

## sdpb

- Fixed the final solution output of the `x` vector, and enabled plain
  text output of the `X` and `Y` diagonal block matrices with the new
  `--writeMatrices` option.  This required splitting up these vectors
  and matrices into separate files.  So the option `outFile` has been
  changed to `outDir`, and all of the plain text solution files go
  into `outDir`.
  
- Added the ability to restart from plain text output generated with
  `--writeMatrices`.  This is useful if restarting using different
  precision or a different number of cores.  Due to limitations in
  GMP, a few bits of precision are lost during the translation to and
  from plain text.  So a run restarted from plain text will not be
  bitwise identical.

- Reorganized the options.

# Version 2.0.4

## sdpb

- Significantly reduced memory usage for large parallel jobs.  In
  addition to ordinary improvements in memory use, there is a new
  option: procGranularity.  This option can further reduce memory use at
  the cost of slower performance.

- Reordered how stopping conditions are checked.  The most visible
  change is that SDPB now checks for primal solutions before primal
  jumps.  This also fixes a bug where SDPB would hang with the option
  --findPrimalFeasible.

- Changed the logic for how output and checkpoint directory names are
  generated.  Instead of replacing any extension on sdpDir, sdpb now
  unconditionally adds ".out" or ".ck".  This prevents problems when,
  for example, there is a decimal number in sdpDir.

- Added a --version option.

## pvm2sdp

- Significantly reduced memory usage.

## sdp2input

- Fixed a corner case that was rejecting valid polynomials.

# Version 2.0.3

## sdpb

- Fix computation of the primal error

# Version 2.0.2

## sdpb

- Fix a bug that was erroneously writing checkpoints during timing
  runs

## sdp2input

- Fix a bug when computing normalization
- Handle parsing of constant polynomials in Mathematica input
- Handle DampedRational's that are just a constant

# Version 2.0.1

## sdpb

- Include training time in maxRunttime
- Fix a corner case in boost autodetection

# Version 2.0.0

- Initial release.
