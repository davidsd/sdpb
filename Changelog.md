# Unreleased

- Refuse repeated sample points and nonpositive sample weights on both domains.
- Both programs refuse a working basis inconsistent with control.json.
- Check the Gram matrix and CBOR part precisions against expected cancellation.
- Library callers must set a memory limit when available memory is unknown.
- Check the primal jump if the corrected dual loses its sign in SDPA mode.
- Protect starts and retry destinations. Check both temporary report paths before solving.
  Precision requests record the absolute path to the iterate.
- The oracle keeps its two latest binary generations across replies.
- Reject invalid, positive sub-byte and overflowing memory limits. Only zero means unlimited.

`pmp2sdp` uses less memory when collecting matrices from several input files.
It reserves space for all the matrices on each process before moving them.
In the original basis, a process working alone on its inputs now loads CBOR matrix parts
as it converts them. A bad part leaves the previous output in place.

Format 3 binary checkpoints can be read by a different number of processes
when they all have access to the saved files. See [Usage](docs/Usage.md).

## Updating from SDPB 3.1.0

The `pvm2sdp` and `sdp2input` executables have been removed. Use `pmp2sdp` for XML, JSON and Mathematica input. It also reads [CBOR parts](docs/CBOR_parts.md), directly or through NSV files.

The solver in `sdpb` now uses threads. The input, the algorithm and the output files are as before, apart from
what this page lists. It reads SDPs that `pmp2sdp` 3.1.0 has written. In your job scripts, change the following:

| | SDPB 3.1.0 | Now |
|---|---|---|
| Starting `sdpb` | one process per core | **one process per socket,** which uses all its cores, e.g. `srun -n $((2 * SLURM_JOB_NUM_NODES)) --ntasks-per-node 2 --cpus-per-task 64 --mpi=pmi2 build/sdpb ...`. Set `-n` to twice the number of nodes so `srun` does not inherit a larger task count from the job. See [Usage](docs/Usage.md#running-sdpb). `pmp2sdp` also uses threads and keeps a copy of the working basis per process. Start `spectrum` as before |
| `--precision` | no limit | at most 1728 bits for `sdpb` and `approx_objective`. The other programs still have no limit |
| `--procGranularity`, `--maxSharedMemory` | | no effect. SDPB prints a warning |
| `block_timings` | `sdpb` measured the blocks in a first run, or read this file | not used: the costs come from the sizes of the blocks, and there is no such run |
| The precision is too low | SDPB crashed: `A was not numerically HPD` | SDPB ends with `higher precision needed` in `out.txt` and exit code **0**. See [Usage](docs/Usage.md#retrying-a-solve-at-higher-precision) |
| Checkpoints of 3.1.0 | | can't be read. To go on from one, load it with SDPB 3.1.0, write it as text with `--writeSolution=x,y,X,Y`, and pass that folder with `-i` |
| `outer_limits` | | not in this version, use SDPB 3.1.0 |
| `approx_objective` | `--newSdp` and `--writeSolverState` optional, any text solution | **`--newSdp` is required, and the solution has to be a primal-dual optimum:** `out.txt` says `found primal-dual optimal solution`. Keep `out.txt` with the [text solution](docs/Usage.md#running-approx_objective), and use the same precision. Old factor files are ignored. Pass a list to `--newSdp` to share one full-precision factorization. Launch as for `sdpb`. The options `--procGranularity`, `--maxSharedMemory`, `--procsPerNode` and `--writeSolverState` are removed from this program |
| Building | | needs [oneTBB](https://github.com/uxlfoundation/oneTBB). The programs run only on processors with AVX2 and FMA if the machine that builds them has these |

## sdpb

### Threads, speed and memory

- The solver has its own matrices, whose products share the threads of a process, in place of Elemental's distributed ones. Each block belongs to one process. See [their Readme](src/sdpb/matrix/Readme.md) for what became of each part. With several processes, each needs at least two cores.
- `sdpb` computes with whole 64-bit words, so it can be more accurate than `--precision` asks for.
- `sdpb` reads an SDP that was written with a higher precision than its own.
- The search direction precision option also applies to SDPA input. Reduced steps allow for cancellation in sparse traces and refine the dual point at the end. With either setting, SDPA mode refines the point of a feasible jump and checks its equations before it ends the solve. Before, `full` went by the step length alone, and at low precision could report a jump with a point that doesn't solve its equations.
- New option `--searchDirectionPrecision`, `reduced` (the default) or `full`. With `reduced`, the matrices that are used only to compute the search direction have the estimated number of bits it needs. This makes a solve up to twice as fast. x, X, y, Y and the errors still have all bits, and the tests that end a solve are the same. A solve usually takes the same number of steps, but the last digits of its numbers differ from those with `full`. In each step SDPB estimates how many bits of the direction are right (`direction_bits` in `iterations.json`), and computes the step again with all bits if there are fewer than 24. The solver reports how many repeated directions still had fewer than 24 right bits at full precision. If you see this message, try increasing `--precision`. The message does not change which steps are taken. See [Precision of the search direction](docs/Usage.md#precision-of-the-search-direction).
- At regular verbosity or higher, `sdpb` reports the peak active matrix memory on the fullest node and the timer that reached it.
- Products by compressed matrices accumulate 64 columns at a time. This can change the last digits of a step.
- New option `--maxMemory`: how much memory `sdpb` keeps for reuse on each node, 70% of `MemAvailable` by default. Give a solve that needs more a larger share, e.g. `--maxMemory=90%`. A percentage respects the memory limit of the job (e.g. Slurm's `--mem`), if that leaves less than the node has available. (On `master` after 3.1.0 the option had another meaning: a limit for the estimated memory, 80% by default, and SDPB stopped if it couldn't stay within it.)
- `--verbosity debug` prints detailed memory estimates.
- Below `--verbosity debug`, memory use no longer grows with the number of iterations. SDPB programs kept every timer they started for the profile, which they write only at `--verbosity debug`. In `sdpb` this grew every iteration, by several GB per node on large, long runs. See [#308](https://github.com/davidsd/sdpb/pull/308).
- `--maxRuntime` includes the final checkpoint: SDPB stops earlier if another step and the checkpoint would not fit.

### Fewer iterations

- After the corrector phase, SDPB solves once more for a change of the search direction (Gondzio's centrality correction), which lets the step be longer. In the logs, `centralityCorrection` and `correctSearchDirection` are its times. SDPA mode does the same. It also takes separate primal and dual step lengths at a point that is both primal and dual feasible, where it took the shorter of the two for both before.
- The default of `--stepLengthReduction` is 0.9, not 0.7. With the correction, these longer steps work for nearly all problems. If your scripts pass 0.7, take the option out. In rare cases 0.9 fails where 0.7 works (we saw it on badly scaled random problems): if a solve that worked before ends with `higher precision needed`, or its steps become ten times smaller in each iteration, try `--stepLengthReduction=0.7`.
- On most of our test problems, a whole solve that ran with 0.7 before takes a quarter to nearly a half less time. Where 0.9 was used before and worked well, there is little to gain: each iteration takes 5 to 20% longer, and the two such problems we tried took 1% and 4% longer in all.

### When a solve ends

- If a dual jump fails its objective test, SDPB still checks the primal jump.
- SDPB refuses conflicting normalization indices and preserves the previous
  iterate until a replacement is ready. Keep the checkpoint directory for
  a higher-precision retry.

- The programs wait for worker threads to finish before finalizing MPI. This avoids a rare crash at exit after writing a solution.
- Before SDPB reports a point as feasible or optimal, it computes the residues and errors again, more accurately. It takes the size of the problem's numbers and the rounding errors into account. This can change a decision on badly scaled data.
- SDPB checks a full primal or dual step (a "jump") before it ends the solve: rounding errors can also make a step full. If the errors that are left can't be removed at this precision, it ends with `higher precision needed`.
- The new end `initial point off-scale for this SDP` says that `--initialMatrixScalePrimal` or `--initialMatrixScaleDual` doesn't fit the problem.
- With `higher precision needed`, SDPB saves its current point as text in `<checkpointDir>/higher_precision/iterate`. A run with a higher `--precision` can start from it.
- The maximal condition number of the blocks of Y is printed with the name `Y_cholesky`. It was `X_cholesky`.
- In a problem without an objective, `--detectPrimalFeasibleJump` ends the solve only once the primal objective is negative too. Only then does a solution of the primal equations prove that there is no functional. Before, SDPB could report a primal feasible jump ("allowed") for a problem that has a functional: for a y between 1 and 100, at the first step. In SDPA's format the same holds for `--detectDualFeasibleJump` if c = 0.

### Checkpoints

- A saved state records which problem it belongs to: the blocks, the rule for their points, the working basis, the component that the normalization leaves out, and the scales. SDPB stops if a state is loaded for another problem, and says what differs. Other coefficients are allowed. If neither the state nor the SDP has a record, since earlier versions wrote them, SDPB starts with a warning. If only one has none, SDPB stops: to go on from an old state, use the SDP that it was computed with. See [Usage](docs/Usage.md#checkpoints).
- `-i ''` starts cold without moving a checkpoint aside.
- A checkpoint never overwrites files of the checkpoint that `--checkpointDir` already holds. Before, a failed save of a new run into a used folder could leave a mix of two runs, which SDPB then loaded without an error.
- SDPB no longer starts from a folder whose text files are of several runs, or of a run that was stopped while it wrote them.
- X and Y from a text checkpoint are made symmetric when SDPB reads them. A small antisymmetric part made the resumed run fail at a later iteration.

### Scans over OPE coefficients

`ope_oracle` and `approx_objective` reserve standard output for JSON results before MPI starts. Library messages go to standard error.

The new program `ope_oracle` reads an SDP once and then tests one vector or ellipsoid of OPE coefficients after another, each solve starting from the one before. In reduced precision it carries the last step's estimate of the required precision into the next request. The errors in a reply are the solver's own, including when it stops without an answer. See [Usage](docs/Usage.md#testing-ope-coefficients). In the library, `Loaded_SDP` solves one SDP several times, also with other rows for a matrix of constants.

### SDPA solver

For many variables SDPA mode now forms the Schur complement in ranges of columns sized from `--maxMemory`.
The distributed factorization no longer requires a full temporary copy on every process.

`sdpb` can now solve general (non-polynomial) semidefinite programs in SDPA format: pass a `.dat`, `.dat-s`, `.dat.gz` or `.dat-s.gz` file to `--sdpDir`.
SDPB also reads an extension of the format: a comment line `"sdpb.objectiveConst <value>"` adds a constant to the objective.
For SDPA problems, `--writeSolution` accepts `x`, `X` and `Y`; the default is `x`.
See [Solving SDPA problems](docs/Usage.md#solving-sdpa-problems) for details, and for a comparison with [sdpa-gmp-omp](https://github.com/Canonical111/sdpa-gmp-omp).

### out.json

SDPB now writes its results also to `out.json`, a format for scripts: the terminate reason as a fixed name (e.g. `"PrimalDualOptimal"`) and as text, the objectives and errors at full precision (for SDPB problems also the two parts of `primalError`, `P-err` and `p-err` in the log), the runtime, start and end times, SDPB version, command line, number of MPI processes and nodes, and peak memory (RSS) per process and per node.
SDPB removes `out.json` when it starts and writes it after all other outputs, so its presence means that the run finished.
`out.txt` keeps its format. It gets its name only after the other solution files have been written.
`spectrum` reads `dualityGap` from `out.json`, or from `out.txt` if there is no `out.json` or `out.txt` is newer.
See [Results](docs/Usage.md#results) and [#289](https://github.com/davidsd/sdpb/issues/289).

### z.txt

Fixed precision loss in `z.txt`. The component of z eliminated by the normalization (the one with the largest |n_k|) was formed and printed at SDPB's precision, so when z is large (e.g. after a dual feasible jump at low precision) the written z could have n·z far from 1.
Now it is formed from the written values of the other components at a higher precision, so that the written z satisfies n·z = 1 to SDPB's precision. This component has more digits than the others. SDPB checks n·z of the written file and prints a warning if the check fails.

See [#331](https://github.com/davidsd/sdpb/pull/331).

## pmp2sdp

- The solver and converter check the working basis against its recorded
  identifier. Block reuse also requires a normalization identifier at
  conversion precision. Convert older donors in full once.
- The installed in-memory converter preserves a constant objective exactly.
  Keep directory donors separate from output. An interruption after
  removing the previous output and before renaming can leave no destination.

- The converter now checks cancellation separately in each component at every sample point when changing the functional basis. This includes polynomial evaluation. It refuses a zero obtained from nonzero terms. To reuse blocks made with an earlier working basis, first convert in full with `--workingBasisFrom`. See [Input precision](docs/Usage.md#input-precision).

New options for large problems:
- `--encodingPoints` writes the SDP at other points than the sample points, and `--workingBasisPrecision` in another basis of the functional. The program is the same, but better conditioned: SDPB can need fewer iterations and a lower precision. `--workingBasisFrom` uses the basis of another SDP, so that SDPB can start from its iterate. `--startMeasureExponent` sets the scales for a cold start of a feasibility problem. See [Conditioning of the SDP](docs/Usage.md#conditioning-of-the-sdp).
- `pmp2sdp` now uses the solver’s matrix arithmetic. Recomputing a working basis with `--workingBasisPrecision` can change its last digits. If a saved state records a different basis, `sdpb` refuses it and reports both basis identifiers. To restart, keep the original SDP or use `pmp2sdp --workingBasisFrom <original SDP directory>` when converting again.
- `--reuseSdp` takes the blocks of input files that did not change from another SDP, and `--replaceInput` names all files that did. The other SDP must be written by this version. See [Reusing blocks of another SDP](docs/Usage.md#reusing-blocks-of-another-sdp).
- `--pmpPrecision` says how many bits of the input are correct. `pmp2sdp` stops if the conversion would lose too many of them. See [Input precision](docs/Usage.md#input-precision).
- `--maxNumPoles`, and the pmp.json field `"maxNumPoles"` for a single block: `pmp2sdp` creates `reducedPrefactor` from `prefactor` by keeping up to `maxNumPoles` rightmost poles. See [#294](https://github.com/davidsd/sdpb/pull/294).

New input:
- A JSON matrix can impose positivity on a [closed interval](docs/Usage.md#positivity-on-a-closed-interval), with optional Chebyshev coefficients, following Zechuan Zheng's implementation. Such programs use version 2 of the problem record.
- Field `"label"` in pmp.json: a label for a matrix, for example its symmetry sector, which is kept in `control.json` and `pmp_info.json`. Several matrices can have the same.
- In `pmp2sdp` a block can give polynomial values at distinct sample points (`"sampledValues"`), including with `--workingBasisPrecision` and `--workingBasisFrom`. `pmp2functions` accepts only polynomial coefficients on the half-line.

`pmp2sdp` is faster and needs less memory: it converts and writes one block after the other instead of all at once, several processes evaluate the polynomials of a large block together, zero polynomials are not stored, and only the process that has a block parses its numbers.

An interrupted `pmp2sdp` no longer leaves an incomplete SDP: the SDP gets its name when all its files are written. SIGTERM ends `pmp2sdp`.

`pmp2sdp` replaces its `--output` only if that is empty, an SDP (it has a `control.json`) or what a stopped run has left of one, and never the current directory or one that contains it. Before, it deleted whatever was there, e.g. all files in the current directory for `--output .`. An output path that ends with `/` or `/.` works. A file list in `--input` or `--replaceInput` is not overwritten either.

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
- A constant constraint is tested with the value of its `reducedPrefactor`, not with its `reducedSampleScalings`, since `pmp2sdp` can change these. If the input has its own scalings for such a constraint, `spectrum` can list other zeros for it than SDPB 3.1.0.

See [#297](https://github.com/davidsd/sdpb/pull/297) for details.

## Bugfixes

- Fix [#277](https://github.com/davidsd/sdpb/issues/277) SDPB throws an error if the solver exits after a single iteration
- Fix [#295](https://github.com/davidsd/sdpb/issues/295) Hot-starting from a sister-point checkpoint crashes mid-iteration with `vector::_M_range_check 9 >= 5`
- Fix [#287](https://github.com/davidsd/sdpb/issues/287) spectrum: computing lambda fails when `reducedPrefactor=inf` 
- Fix [#281](https://github.com/davidsd/sdpb/issues/281) Excessive memory usage after timing run
- `--initialCheckpointDir` and `--checkpointDir` can name the same directory in two ways, e.g. `./ck` and `ck`. Before, `sdpb` stopped with "cannot copy file: File exists".
- `pmp2sdp` no longer warns that `prefactor` is not specified for every block that has a `reducedPrefactor`, only if it is really missing.
- An SDP without blocks, or with a damaged `control.json` or `block_info` file, is refused with a message. Before, SDPB crashed.
- If the profiling folder of an earlier run can't be moved aside, SDPB prints a warning. Before, some processes waited forever at the end of the run.
- XML input: a matrix without `<rows>` or `<cols>` is refused. Before, it took the size of the matrix before it.
- `pmp2sdp` writes a valid `control.json` if its command contains a quotation mark.

## Other improvements

- All C++ code is in `namespace Sdpb` (`Sdpb::Sdpa` for the SDPA solver), the first step to using SDPB as a library. The macros that headers define have the prefix `SDPB_` (`SDPB_ASSERT`, `SDPB_ASSERT_EQUAL`, `SDPB_RUNTIME_ERROR`, `SDPB_PRINT_WARNING`, ...). `.clang-format` no longer indents namespace bodies. The change was made by `dev/namespace_sdpb.py`; move branches made before it onto it with `dev/rebase_namespace.sh` rather than with a plain rebase.
- SDPB can be used as a C++ library: `cmake --install` and `./waf install` also install the static library `libsdpb` (about 200 MB with debug information) and its headers (`include/sdpb/`), with a CMake package (`find_package(SDPB)`, target `SDPB::sdpb`) and a pkg-config file (`sdpb.pc`, waf). To install only the programs, use `-DSDPB_INSTALL_LIBRARY=OFF` or `./waf configure --no-install-library`. `ctest` also tests the install (`cmake_package`, `installed_headers`). See [Using SDPB as a library](Install.md#using-sdpb-as-a-library).
- The source tree is reorganized: the library code is in `src/sdpb/` (`src/sdpb/pmp`, `src/sdpb/sdp_solve`, ...), the programs in `apps/` (`apps/sdpb`, `apps/pmp2sdp`, ...), and `#include` paths start from `src/`, e.g. `"sdpb/pmp/Polynomial_Matrix_Program.hxx"`. The six library parts are built as one library (CMake target `sdpb_lib`, `build/libsdpb.a`), which replaces their CMake targets and static libraries. The move was made by `dev/layout_sdpb.py`; move branches made before it onto it with `dev/rebase_layout.py` rather than with a plain rebase.
- libsdpb converts polynomial matrix programs as `pmp2sdp` does, from inputs that your program provides ([#365](https://github.com/davidsd/sdpb/issues/365)): files in a format of your own, or blocks made in memory. `pmp2sdp()` (`sdpb/pmp2sdp/pmp2sdp.hxx`) reads, converts and writes the SDP; each input is a `PMP_Source` (`sdpb/pmp_read/PMP_Source.hxx`). See [docs/Library.md](docs/Library.md#converting-a-pmp-from-your-own-input). `pmp2sdp`'s options and output are unchanged; an error while reading an input file is now reported as `Error when reading <file>: ...` (with the number of the block, for an error in one), a vector of polynomials that is not as long as the objective is reported with its file and block, and the other errors of the reader say "the input" instead of "input file(s)". The same holds for `pmp2functions`, which reads its input with the same code.
- libsdpb solves SDPs as `sdpb` does and returns the solution in memory ([#365](https://github.com/davidsd/sdpb/issues/365)): `solve()` (`sdpb/solve/solve.hxx`), also for an SDP in memory (`SDP_Source`), and starting from the solution of another solve. `Sdpa::solve()` does the same for SDPA files. See [docs/Library.md](docs/Library.md#solving-an-sdp). `sdpb` now refuses an SDP whose normalization is all zeros (`pmp2sdp` can't write one). The solver's internal headers (`sdpb/sdp_solve/sdp_solve.hxx` and what it includes) are not installed any more.
- `Environment` initializes MPI with thread support. A program that initializes MPI itself must ask for at least `MPI_THREAD_SERIALIZED` (`MPI_THREAD_MULTIPLE` with hybrid Elemental), and finalizes it itself too.
- `Environment` handles SIGTERM only for programs that ask for it (`Sigterm_Handling::stop_solver`), as `sdpb` does. In the other programs, e.g. `pmp2sdp`, SIGTERM ends the program at once.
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
