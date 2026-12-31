# Usage

Details of how SDPB works are described in the
[manual](SDPB_Manual/SDPB-Manual.pdf). An example input file
[pmp.json](../test/data/end-to-end_tests/1d/input/pmp.json) is included with the source code.

Some known issues and workaround are described [below](#common-issues-and-workarounds).
You may also [find](https://github.com/davidsd/sdpb/issues) unresolved issues
or [report](https://github.com/davidsd/sdpb/issues/new) a new one in the GitHub repository.

The build system creates the executables `pmp2sdp` and
`sdpb` in the `build` directory.  There are two steps when running
SDPB.

`sdpb` can also solve general semidefinite programs in SDPA format, see [Solving SDPA problems](#solving-sdpa-problems).

## Create input files

You will normally start with a Polynomial Matrix Program (PMP) described in a file (or several files) in JSON,
Mathematica, or XML format. These
files
must first be converted, using `pmp2sdp`, into an SDP format
that SDPB can quickly load.  The format is described in
[SDPB_input_format.md](SDPB_input_format.md).  When creating these
input files, you must choose a working precision. You
should use the same precision as when you run `sdpb` (you may also use larger precision if you are using `pmp2sdp`
with `--outputFormat=json`). `pmp2sdp` will run
faster in parallel.

### Converting PMP to SDP

Use `pmp2sdp` to create SDPB input from files with a PMP. The usage is

    pmp2sdp --precision=[PRECISION] --input=[INPUT] --output=[OUTPUT]

`[PRECISION]` is the number of bits of precision used in the
conversion.  `[INPUT]` is a single Mathematica, JSON, XML or NSV
(Null Separated Value) file. `[OUTPUT]` is an output directory.
If there is an SDP already, i.e. a directory with a `control.json`, `pmp2sdp` deletes it before it writes, with everything
in the directory, so don't keep input files there. It also replaces what a stopped run has left of an SDP, if all files have
names that `pmp2sdp` writes. It refuses to replace anything else: another directory that isn't empty, a file that isn't a zip
that `pmp2sdp --zip` wrote, or the current directory. While it runs, it uses the directory `[OUTPUT]_temp`.

You can also use `--maxNumPoles` to downsample the PMP (see Section 4.3 in https://arxiv.org/abs/2509.14307), and `--outputFormat` and `--zip` to specify output file format. Call `pmp2sdp --help` to see options description. 

The single file Mathematica and JSON formats are described in Section
3.2 of the [manual](SDPB_Manual/SDPB-Manual.pdf). In addition, for JSON there
is a [schema](json_schema/pmp_schema.json).
A constraint (an element of `PositiveMatrixWithPrefactorArray`) can have a label in JSON, for example its symmetry sector:
`"label": "odd, spin 1"`. Several constraints can have the same label. `pmp2sdp` keeps it in `pmp_info.json` in the output directory,
so that you can find the blocks of a constraint there.
The format for the XML files is described in Section 3.1 of
[the manual](SDPB_Manual/SDPB-Manual.pdf).

The NSV format allows you to load a PMP from multiple files.
NSV files contain a list of files, separated by null's (`'\0'`).
When using multiple files, each component is optional.
Multiple elements of `PositiveMatrixWithPrefactor` will be concatenated together.
Multiple versions of `normalization` or `objective` are allowed as long as they are identical.

An objective exactly proportional to the normalization gives a constant and a zero vector in the SDP.
The converter checks proportionality on the numbers read at conversion precision.
Decimal input can round to numbers that are no longer proportional. To ask only about feasibility, give a zero objective.

One way to generate NSV files is with the `find` command.  For
example, if you have a directory `input` with many files, you can
generate an NSV file with the command

    find input/ -name "*.m" -print0 > file_list.nsv

`pmp2sdp` assumes that files ending with `.nsv` are NSV,
files ending with `.json` are JSON, `.m` is
Mathematica, and `.xml` is XML.
NSV files can also recursively reference other NSV files.

There is an example [pmp.json](../test/data/end-to-end_tests/1d/input/pmp.json) with a simple one-dimensional PMP
described in manual.
Other JSON files in the folder [test/data/end-to-end_tests/1d/input/](../test/data/end-to-end_tests/1d/input/)
illustrate different ways to define the same PMP.

There are also example input files in
[Mathematica](../test/data/pmp2sdp/m/pmp.m),
[JSON](../test/data/pmp2sdp/json/pmp.json), and
[NSV](../test/data/pmp2sdp/m/file_list.nsv) format. They all define the same
SDP (having three blocks), with the NSV example loading the PMP from two Mathematica files:
[pmp\_split1.m](../test/data/pmp2sdp/m/pmp_split1.m) and
[pmp\_split2.m](../test/data/pmp2sdp/m/pmp_split2.m).

#### Conditioning of the SDP

The same program can be written as an SDP in different coordinates. They change neither the feasible set nor the optimum, but
how many iterations and which precision SDPB needs. By default, `pmp2sdp` writes the SDP at the sample points that define the
program, in the components of the functional that the input has. For large problems, use

    pmp2sdp --encodingPoints poleQuadrature --workingBasisPrecision 384 --precision=[PRECISION] --input=[INPUT] --output=[OUTPUT]

- `--encodingPoints poleQuadrature` writes the SDP at other points, chosen for the measure made from the poles of each
block's reduced prefactor.
- `--workingBasisPrecision` writes it in another basis of the functional, the **working basis**, in which the matrix Q of
SDPB's first iteration is close to the identity. Then SDPB can run at a lower precision. The basis in which the program
is given is the **original basis**. The directory `frame` of the SDP has what is needed to take a solution back to it.
For the same purpose, `pmp2sdp` also multiplies the weights of the sample points of some blocks by constants
(`startMeasureFactors` in `pmp_info.json`). SDPB undoes both, see [below](#solving-an-sdp-in-a-working-basis).

The change of basis combines the functional components at each sample point.

Making a new working basis uses the solver's matrix kernels. The limit for
`--workingBasisPrecision` is 1,728 bits in the default build, or the largest
precision compiled into a custom build. Reading a basis with `--workingBasisFrom`
does not require kernels at the precision used to make it.
Applying a basis uses GMP at the conversion precision, including both extra
precisions when encoding points are computed. This precision can exceed
the compiled limit.

Both steps cancel digits. They are done at a higher precision, set by `--encodingExtraPrecision` and
`--workingBasisExtraPrecision`. `pmp2sdp` prints how many digits cancel in the blocks, including reused blocks
for the change of basis. It reports the loss in the objective and normalization separately for that step.
It stops if too few digits remain. The Gram matrix squares the condition number, so
the working basis must have been made with at least twice its estimated loss in
decimal digits plus five digits. This applies also to a supplied basis.

For the change of basis the converter evaluates polynomials on the input grid first. At each sample point it
compares the sum of absolute terms with the absolute result, separately for every matrix entry and every
functional component. It makes the same comparison for each component of the objective and normalization.
The absolute terms include the evaluation of each polynomial, with absolute coefficients and argument for
monomials and the triangle inequality at each step of the Chebyshev recurrence. Supplied samples enter as given.
The estimated loss is the base-two logarithm of the ratio rounded up to whole bits. The converter reserves
at least 32 more working bits for arithmetic, increasing this allowance to four plus the rounded-up base-two
logarithm of the number of operations along a term's path if larger.

An empty sum or a sum of zero terms costs no digits. If nonzero terms sum to zero, there is no finite relative
estimate and the converter stops, even for a genuine cancellation. Check whether the cancelling terms can be
omitted from the input without changing the problem. For a symmetry of the objective or normalization,
convert without a working basis. Otherwise try more input digits and more
`--workingBasisExtraPrecision`. For a finite loss the diagnostic gives the extra precision needed at the
reported component and point. Other components may need more.

The default is `--encodingPoints samplePoints`.

An objective exactly proportional to the normalization gives a constant and a zero vector in the SDP.
The converter checks proportionality on the numbers read at conversion precision, before changing basis.
Decimal input can round to numbers that are no longer proportional. To ask only about feasibility, give a zero objective.

If the program has no objective, i.e. you only ask whether it is feasible, then the scales of its rows matter for a cold
start. With the two options above, `pmp2sdp` multiplies the scaling of each point by G^(−a), where G is the largest absolute
value in the rows of this point before the change of basis. `--startMeasureExponent` sets a, from 0 (scalings as they were) to 1
(all G become equal); the default is 0.5. This doesn't change the feasible set. A program with an objective keeps its scalings.
With `--workingBasisFrom`, the scalings are those of the other SDP, and `--startMeasureExponent` is refused.

To start SDPB from an iterate of another SDP, write the new one in the same coordinates:

    pmp2sdp --encodingPoints poleQuadrature --workingBasisFrom old_sdp ...

`--encodingPoints` must be the same as for the old SDP: `sdpb` compares it with the iterate's own record.

#### Input precision

Give `--pmpPrecision B` when the input is correct to B bits after losses in its construction. The converter
rejects an estimated loss exceeding B minus the requested output precision. It adds no safety margin.
It checks, each by itself, the change of basis, solving the normalization for one component in each block and the objective,
and interpolation of samples. With a working basis, even coefficient input is interpolated from samples
when changing grids. The converter cannot detect input errors beyond the declared digits.
These separate estimates do not certify the accuracy of the final SDP.

#### Reusing blocks of another SDP

For example, after overwriting `point.json` in place, run

    pmp2sdp -p 512 -i pmp.nsv -o new --reuseSdp old --replaceInput point.json

Use an SDP directory as the donor. With either `--reuseSdp` or `--workingBasisFrom`,
keep the donor and output directories disjoint. The converter and solver compare
`frame/basis.txt` with its recorded identifier when present. The presence
of the directory must agree with both the problem record and the settings
in `control.json` whenever those fields exist. Keep the matrix
and the rest of the SDP together. An older basis without this identifier
cannot be checked against its original contents.

Name **every new or changed file** with `--replaceInput` (repeatable, also accepts an NSV list). Use the new paths.
Include files with no blocks of their own, such as a separate objective. Every other file must have blocks in the old
SDP's `pmp_info.json`. You are asserting that their contents are unchanged. The converter links or copies those blocks
without comparing contents. The options and the normalization must be the same, and with `--encodingPoints file` the points of
the reused blocks too. An SDP of an older version, without `"problem"` or
`"normalization_hash"` in `control.json`, must be converted in full first. The latter
identifies the normalization at conversion precision. A difference too small to see
in `normalization.json` can change an entire column through cancellation.

If the old SDP has a working basis, the update takes that basis and its measure as with `--workingBasisFrom old`. Keep each
reused block at the same index. The scale of a constant block then depends only on that block and the fixed change of
basis. `frame/frame.json` records the cancellation and the scale after conversion for each block, so a linked block
contributes as it would in a full conversion. If an older SDP lacks these records or the per-component check at every point,
convert once in full with
`--workingBasisFrom`.

## Running SDPB

Choose fresh output and checkpoint directories. Check for a successful exit and verify the normalization of `z.txt` before using it. Restart only from all the components of a single run. For an older binary checkpoint, export text with the original version using `--writeSolution=x,y,X,Y` (SDPA uses `x,X,Y`) and pass the folder to `--initialCheckpointDir`.

The options to SDPB are described in detail in the help text, obtained
by running `build/sdpb --help`. The most important options are `-s [--sdpDir]` and
`--precision`, the number of bits, at most 1728. `approx_objective` has the same limit. (`pmp2sdp` can use more digits, and `sdpb` reads an
SDP that was written with more bits. If you need to solve with more, use SDPB 3.1.0.)
You can specify output and checkpoint directories by `-o [ --outDir ]` and `-c [ --checkpointDir ]`, respectively.

The threads of an SDPB process share its work and its memory. On your own laptop, one process uses all cores:

    build/sdpb --precision=1024 -s test/data/sdp.zip -o test/out/sdpb -c test/out/sdpb/ck

On a cluster, start one MPI process per socket, and let it use all cores of the socket. For nodes with 2 sockets of 64
cores each, the command in a Slurm batch file is

    srun --ntasks-per-node 2 --cpus-per-task 64 --mpi=pmi2 build/sdpb --precision=1024 -s test/data/sdp.zip -o test/out/sdpb -c test/out/sdpb/ck

or, with Open MPI's `mpirun`,

    mpirun --map-by ppr:1:socket --bind-to socket build/sdpb --precision=1024 -s test/data/sdp.zip -o test/out/sdpb -c test/out/sdpb/ck

SDPB prints the numbers of processes, nodes and threads when it starts. The threads should be as many as the cores that
you asked for. Open MPI's `mpirun -n 1` and `mpirun -n 2` alone bind each process to a single core; SDPB warns if that
leaves the rest of the computer idle.
When launching several processes, give each at least two cores.
`pmp2sdp` also uses threads. Processes can share the work of sampling a large polynomial matrix.

The documentation for your HPC system will tell you how to write a
batch script and invoke MPI programs.
Note also that usually you have to **load modules** on your HPC before running SDPB. You can find the corresponding
command in installations instructions for your HPC (see [docs/site_installs](site_installs) folder). For example,
on [Expanse](site_installs/Expanse.md) this command reads

    module load cpu/0.15.4 gcc/10.2.0 openmpi/4.0.4 gmp/6.1.2 mpfr/4.0.2 cmake/3.18.2 openblas/dynamic/0.3.7


### Precision of the search direction

In each step SDPB computes a search direction (dx, dX, dy, dY) and goes along it as far as X and Y stay positive. The
direction doesn't need all bits of `--precision`: one that is right to a few digits makes nearly the same step.
`--searchDirectionPrecision` says how the matrices are computed that serve only to find it, the Cholesky factor L of the
Schur complement S, P = L^{-1} B, and Q = P^T P. They take most of the time of a step.

- `reduced` (the default): with only as many bits as the direction needs. SDPB finds this number in each step from what was
  lost in the step before. The first step has full precision. Before it takes a step, SDPB measures how well the direction
  solves its equations. If fewer than 24 bits are right, it computes the step again with full precision. It does the same if
  a matrix can't be factored with the reduced bits, if the Schur matrix of a problem in SDPA format has lost too many of them,
  or if the solve would end with a feasible jump whose point doesn't solve the equations.
  At the end SDPB reports how many repeated directions still fell short of 24 bits, if any. A higher
  `--precision` can help in that case. This message does not trigger another retry.
- `full`: with all bits of `--precision`, as SDPB 3.1.0 and earlier.

The point (x, X, y, Y), the residuals, the step lengths and the tests for termination always have all bits, so an answer has
to pass the same tests with both. With large blocks `reduced` is about twice as fast, with small ones 1.1 to 1.5 times. In
most problems both take the same number of steps, and the numbers printed for a step agree to about 7 digits or more. The
errors don't: with `reduced`, the direction leaves small errors in the equations, which are removed at the end of the solve.
If it is stopped before, by `--maxIterations` for example, its point still has them.

Searches need no setting of their own, also if they start each solve from the state of another one and rely on feasible
jumps, as searches for islands and OPE coefficients do. `full` is there for comparisons: to check an answer, or to compare
the steps of two builds of SDPB digit by digit. (Those of SDPB 3.1.0 differ in any case, since it has no
[centrality correction](../Changelog.md#fewer-iterations).)

`direction_bits` in `iterations.json` says how many bits of the direction were right in each step, with both settings. This
is measured with all bits from the linear equations that the direction should solve, relative to the size of a step to the
boundary, so it finds an error from any part of the computation of L, P, Q, dx and dy. The number is an upper limit: if L or
Q is so wrong that it hides a part of the error, there are fewer. The check covers how well the linear equations are solved.
It doesn't cover the predictor's error in the centering target, which can cost steps but can't spoil the constraints or an
answer. At the end SDPB prints how many steps it computed again. There should be none in most solves.

A solve can go on with one from a state that was saved with the other. If it had already reached feasible points, the first
steps remove the errors that `reduced` had left. With `--detectPrimalFeasibleJump` or `--detectDualFeasibleJump`, such a step
counts as a jump and ends the solve. `out.json` says which one a solve had. For input in SDPA format,
the same option controls the precision of the Schur matrix and its factorization. When the solver forms the entries by
traces, it allows extra bits for cancellation in those traces. With either setting, a dual jump requires each actual
dual residual after refinement to be below its threshold or within the rounding error of its own terms, measured
relative to the sum of their absolute values including the corresponding entry of c. A primal jump uses X recomputed
from x. A failed check on a jump after a step with all bits asks for higher precision.

### Time limit

The time limit `--maxRuntime` governs starting the next iteration, including an
allowance for the final checkpoint. An answer already reached at the current
point takes precedence even if the limit has passed. SDPB stops
before taking another step if the elapsed time plus the longest iteration
and the last checkpoint write reaches the limit. At the start of each
process, including each new precision, the iteration estimate is zero
and the write estimate is the time to read and initialize the problem.
An unexpectedly slow first step or a filesystem stall can still cause
an overrun. Allow separate time for process launch and batch cleanup.

### Checkpoints

SDPB saves its state regularly to `--checkpointDir`. If this directory has a checkpoint, SDPB goes on from it.
Each rank removes only its own files older than the last two binary generations.
Repeated solves on one loaded SDP share this history at the same destination.
After an interruption the writer skips occupied generation numbers and uses
a free temporary metadata name. Abandoned files remain for inspection.
Pass `-i ''` to start cold and still save to that directory. The old checkpoint stays there until the first new one is complete.

If different runs have the same blocks and only other coefficients, you can start one from a checkpoint of another. For
example, if you have a checkpoint in `test/out/test.ck`, you can use it for a different input in `test/data/sdp2.zip` with

    build/sdpb --precision=1024 -s test/data/sdp2.zip -i test/out/test.ck

SDPB stops if there is no checkpoint in the directory that you give with `-i`.

A format 3 binary checkpoint can be read with different numbers of processes and threads and at a different precision if every process can read the entire checkpoint directory.
A text solution with all of x, y, X and Y (`--writeSolution=x,y,X,Y`) can also be read with `-i`, by any number of processes.

Binary checkpoints of SDPB 3.1.0 and earlier can't be read. To go on from one, load it with that version, write a text
solution, and pass its folder with `-i`. Don't leave the old binary files in this folder: SDPB looks for binary
checkpoints first.

The converter identifies the matrices in input order by file name and
position. It also records their dimensions, their numbers of points and the
component eliminated by normalization. SDPB checks that record when reading a
checkpoint. A permutation of the same blocks is an error. If the files have
different names, check the correspondence yourself. Coefficients may change.
Keep the same sample points. Older states and SDPs without this record can be
used together, with only a size check. Mixing a state with a record and an
SDP without one, or conversely, is an error.

- The files of a text solution are a state only if one run has written all of x, y, X
  and Y (for an SDPA problem x, X and Y). While SDPB writes them, `problem.json` has `null` in place of the record. It
  keeps that if the run was stopped, or wrote only some of them to a folder with an
  older X. SDPB refuses to start from such a folder.

### Starting scales for a bound

The default initial scale is 1e20 on both sides. If a cold solve ends with
`initial point off-scale for this SDP`, adjust `--initialMatrixScalePrimal`
and `--initialMatrixScaleDual` to the size of the matrices in a similar solve.
This termination gives no information about feasibility.

### Checking an optimum when constraints use very different units or almost coincide

A small absolute error can hide a violation of a constraint written in
very small units. In a test with three nonnegative variables and two linear
equalities, scaling one positivity constraint by `1e-16` changed the reported
optimum from 3 to 2, starting cold with both initial matrix scales at `1` and
all three stopping thresholds at `1e-10`. With the thresholds at `1e-30` the
same example was correct. These values are specific to that example: smaller
units can need smaller thresholds.

The same can happen if two constraints almost coincide. In a test with two
nonnegative variables and two linear equalities that differ by `2^-140` in one
coefficient, `sdpb` accepted a starting point with objective 1 at 512 bits and
thresholds of `1e-30`, since it satisfies both equalities to that accuracy. The
exact optimum is 3/2. With `--primalErrorThreshold=1e-50` that point wasn't
accepted.

To check an optimum, continue
from its final checkpoint using `-i <checkpointDir>` with much tighter
thresholds, for example `--dualityGapThreshold=1e-100`
`--primalErrorThreshold=1e-100` `--dualErrorThreshold=1e-100` at 512 bits.
Compare the old and new objectives and check feasibility in the original
units. If either check fails, rescale the problem and solve again. Increasing
precision alone can repeat the same error. Agreement alone cannot certify the optimum.

### Retrying a solve at higher precision

This is for an SDP written by `pmp2sdp`. For an SDPA problem, see [below](#solving-sdpa-problems).
If `sdpb` ends with `higher precision needed`, start it again with more bits, from the point that it has saved in the
checkpoint directory:

    build/sdpb --precision=512 -s problem -o problem_out -c problem.ck -i problem.ck/higher_precision/iterate

The request in `higher_precision/request.json` is published last. It records the absolute
path to the iterate. For older requests with a relative path, restart from
the original working directory. A replacement
is staged in a fresh `iterate.new`. Restart with the same checkpoint directory.
If the binary checkpoint contains that same iterate, the request also
names its `generation` in this directory. In that case you can restart
without `-i`. Loading either copy answers the request. After an interruption,
a later complete generation in this directory also answers it. An older
checkpoint or one from another directory cannot do so. Use the
text iterate for requests from older versions without a generation.
A start in a separate subtree of the checkpoint directory is allowed.
Keep it outside the files and directories that SDPB replaces.
Keep output separate from all starts and checkpoint contents. A dedicated
checkpoint directory under the output, e.g. `-o out -c out/ck`, is supported.
If interrupted between renames, SDPB restores the previous text input.
If another request needs an occupied `iterate.new`, keep that directory.
Use the last complete checkpoint as `-i` and a fresh destination as `-c`.
SDPB checks both temporary report paths before solving. Scripts should
remove both reports before launch and check the exit status before reading
either one. An invalid option such as an unsupported precision can stop
the program before it clears the reports.

Use at least the new precision when converting the SDP. Check the termination
reason even after an exit code of zero. Insufficient precision gives no answer.

### Solving an SDP in a working basis

If the SDP was written with `--workingBasisPrecision`, SDPB writes `y.txt` and
`z.txt` in the original basis, and the same vectors in the working basis as
`y_frame.txt` and `z_frame.txt`. The checkpoint and the other solution files refer
to the SDP as it is, in the working basis. To start from a text solution
of the same working basis, keep `y_frame.txt` with it. On output reuse, SDPB
moves obsolete working vectors aside with a numbered suffix such as
`y_frame.txt.0` so they cannot be mistaken for the new solution.

When a solve finishes and writes its final checkpoint, it also writes the folder
`home/` inside it: a checkpoint of the same state for the program as it was given
to `pmp2sdp`. It undoes two things: y is taken to the original basis, and x, X and
Y are rescaled to the original weights of the sample points. Pass this folder with
`-i` to start an SDP that was written with the same `--encodingPoints` but without
a working basis. If the input omitted its normalization, omit it again for
the plain conversion. A solve that was stopped resumes from the checkpoint itself.

If an older export has the wrong eliminated component, convert the input
afresh using the same working basis and normalization convention. Start
with `-i` pointing to the old working checkpoint (the parent of `home`)
and give `-c` a fresh directory. Use the resulting `home` for plain solves.

Keep `home.new` free for the export. A later save retires only an export
identified with the previous checkpoint, keeping all its files in
`home.old-<generation>`. These separate exports can accumulate across oracle replies. Move an unrecognized or interrupted
export aside before retrying. An interrupted replacement can require making
a new export from the checkpoint.

An older SDP, without `start_measure_blocks` in `control.json`, doesn't say which
weights were changed. Then `home/` is not written, and SDPB says so before the solve.
The result and the checkpoint itself are not affected. If `home/` can't be written for
another reason, that is an error like a failure to write the checkpoint: the exit code
is not zero and there is no `out.txt`. The checkpoint is complete by then, so a new run
from it soon has the answer.

### Results

When SDPB finishes, it writes the results to `out.txt` and `out.json` in the output directory.
`out.txt` is kept for existing scripts. For new scripts, read `out.json`.
There is a [JSON schema](json_schema/sdpb_out_schema.json) for it. For example,
`mpirun -n 2 build/sdpb --precision=1024 -s test/data/end-to-end_tests/1d/output/sdp -o out -c out/ck` writes
(digits cut here):

```json
{
  "terminateReason": "PrimalDualOptimal",
  "terminateMessage": "found primal-dual optimal solution",
  "primalObjective": "1.8402657631320492466880401717314830178442512045212736...",
  "dualObjective": "1.8402657631320492466880401717286246693180887724521417...",
  "dualityGap": "7.7661297173122753829153532862270029952457085104591515...e-31",
  "primalError": "2.0080167502867738295098419729651616094325423638593289...e-87",
  "primalErrorMatrix": "2.0080167502867738295098419729651616094325423638593289...e-87",
  "primalErrorVector": "2.0080167502867738295098419729651616094325423638593289...e-107",
  "dualError": "2.1328501406486745968112117666340877478622475822979881...e-304",
  "runtimeSeconds": 3,
  "startTime": "2026-12-05T07:11:52Z",
  "endTime": "2026-12-05T07:11:55Z",
  "sdpbVersion": "3.1.0-197-gd1877a06",
  "commandLine": [
    "build/sdpb",
    "--precision=1024",
    "-s",
    "test/data/end-to-end_tests/1d/output/sdp",
    "-o",
    "out",
    "-c",
    "out/ck"
  ],
  "mpiProcesses": 2,
  "nodes": 1,
  "maxRssPerProcessBytes": 56926208,
  "maxRssPerNodeBytes": 112381952
}
```

- `terminateReason` is one of `PrimalDualOptimal`, `PrimalFeasible`, `DualFeasible`, `PrimalFeasibleJumpDetected`,
  `DualFeasibleJumpDetected`, `MaxComplementarityExceeded`, `MaxIterationsExceeded`, `MaxRuntimeExceeded`,
  `PrimalStepTooSmall`, `DualStepTooSmall`, `InitialPointOffScale`, `HigherPrecisionNeeded`, `SIGTERM_Received`. `terminateMessage` is the text that `out.txt` and the
  log print for it.
- In a problem without an objective, the question is whether there is a functional y. With `--detectPrimalFeasibleJump`, SDPB
  reports `PrimalFeasibleJumpDetected` only once `primalObjective` is negative too (below the constant of the objective, if there
  is one): this proves that there is none. `PrimalFeasible`, from `--findPrimalFeasible`, says only that there is a primal feasible
  point. It proves that there is no y only if `primalObjective` is negative.
- The objectives and errors are strings with all digits of SDPB's precision; a JSON number would usually be read as
  a double.
- `primalError` is the larger of `primalErrorMatrix` and `primalErrorVector`, the errors of the two primal
  constraints: $\max|P|$ with $P = \sum_p A_p x_p - X$, and $\max|p|$ with $p = b - B^T x$ (`P-err` and `p-err` in the
  log and in `iterations.json`). SDPA problems have only `primalError`.
- An error counts as zero if it is below its threshold, or if it is only a rounding error: at most 1,000 units of the last
  place of the terms that it is computed from. So SDPB can report an optimum with, e.g., a `primalError` above
  `--primalErrorThreshold`: at this precision it can't become smaller. This holds for problems with an objective at less than
  1024 bits. Otherwise only the thresholds count.
- For `PrimalDualOptimal` SDPB also checks that the errors are small in units of the problem's own numbers, and that they
  change each objective by less than `--dualityGapThreshold`, relative to the objectives if those are large. So SDPB can go on
  although both errors and the duality gap are below their thresholds. (Both points are different for SDPA problems, see
  [below](#solving-sdpa-problems).)
- `runtimeSeconds` is the time from the start of SDPB (after reading its options) until the solver finished and
  saved its checkpoint, before the solution files are written. It is `Solver runtime` in `out.txt`.
  `startTime` and `endTime` (when `out.json` is written) are in UTC.
- `maxRssPerProcessBytes` is the peak resident memory of the largest MPI process. `maxRssPerNodeBytes` is the
  largest sum, over the processes of a node, of their peaks. It is an upper bound for the node's peak: the
  processes may reach their peaks at different times, and shared memory is counted once for every process that uses it.
- SDPB removes `out.json` from the output directory when it starts and writes it after all other files in the output
  directory, in one step. So if `out.json` exists, the last run finished and wrote all its output.
  If there is no `out.json`, the other files may be missing, incomplete or from an earlier run.

**Stopping a solve.** To stop a solve so that it saves its state and results,
send SIGTERM to the `sdpb` processes or, under Slurm's `srun`, to the job step:
`scancel --signal=TERM <job>.<step>`. It ends after the current iteration.
Don't send the signal to `srun` or `mpirun`: they end the processes within
about a second, without a state or results. Only the last checkpoint saved on
the way is left (`--checkpointInterval`). This was seen with Slurm on Expanse
and with Open MPI 4.0.4 and 5.0.11. Other launchers may differ.

## Testing OPE coefficients

At fixed dimensions, the external operators often contribute to the crossing equations through one symmetric n x n matrix
of constants M, as λᵀ M λ with the vector λ of their OPE coefficients. `ope_oracle` reads such an SDP once, and then answers
for one set of vectors λ after another: is it excluded or allowed? Each solve starts from the end of the one before.

### The SDP and the command

M is a matrix of the program like the others, with polynomials of degree 0, and has a label in the JSON input of `pmp2sdp`:

    {"label": "ope", "prefactor": ..., "polynomials": ...}

    mpirun -n 2 --bind-to none build/ope_oracle -s sdp --opeMatrix ope --precision 256 --detectPrimalFeasibleJump --detectDualFeasibleJump < requests > replies

- Start it like [`sdpb`](#running-sdpb): on a cluster, one process per socket that may use all its cores. Without `--bind-to none`,
  Open MPI's `mpirun -n 2` gives each process a single core.
- `--opeMatrix` is the label of M. No other matrix may have the same. All other options are those of [`sdpb`](#running-sdpb), with the same defaults.
- Requests come from standard input, one JSON object per line, and replies go to standard output in the same way. The log goes
  to standard error. The first line of the output says that the SDP is in memory: `{"opeMatrix":"ope","size":3}`.
- For a program that waits for each reply before it sends the next request, start `ope_oracle` with pipes. With `srun`, `--input=0`
  lets only process zero read.
- **`mpirun` can mix the log into the replies:** Open MPI 5.0.11 did in one of 200 fast solves. Let the command that it starts write
  the log, so that only the replies go through `mpirun`:

      mpirun -n 2 --bind-to none bash -c 'exec "$@" 2>> ope_oracle.log' _ build/ope_oracle -s sdp --opeMatrix ope ... < requests > replies

  **Redirect only the log inside the launched command.** When `mpirun` forwards input, keep the replies going through
  `mpirun` too. If the command redirects the replies to a file or pipe itself, Open MPI 5.0.11 can close the input early
  and `ope_oracle` can exit with status 0. **Count the replies, excluding the header.** If there is no reply for a
  request, the run ended early.

  If a line of the output isn't JSON all the same, or its `number` isn't that of the request, stop: a reply is lost.

### Requests

    {"center": ["1", "3/7", "-0.25"], "axes": [["1/100", "0", "0"], ["0", "1/50", "0"]]}

means all vectors λ = center + Σ_k u_k axis_k with Σ_k u_k² ≤ 1. There can be 0 to n-1 axes: λ and its multiples are the same
test. Without `axes` it is the single vector `center`. The numbers are strings, decimal or fractions, in the order of M's rows.

With q(λ) = λᵀ M λ, `ope_oracle` asks for q(center + Σ_k u_k axis_k) ≥ ½ (1 - Σ_k u_k²) q(center) for all real u_k. This is one
positive semidefinite matrix. For a single vector it is q(λ) ≥ 0. For an ellipsoid it is sufficient, but not necessary: if the
answer is *excluded*, that is true for every vector in it; if it is *allowed*, parts of the ellipsoid can still be excluded.

### Replies

    {"number":1,"request":{...},"answered":true,"precision":256,"terminateReason":"DualFeasibleJumpDetected","start":"cold",
     "iterations":81,"primalObjective":"...","dualObjective":"...","primalError":"...","dualError":"...","M":[[...]],"P":[[...]]}

(on one line).

| Field | Meaning |
|---|---|
| `number` | the number of the request's line |
| `answered` | whether there is an answer. Look at this first |
| `terminateReason` | as in [`out.json`](#results). For a program without an objective, `DualFeasibleJumpDetected`, `DualFeasible` and `PrimalDualOptimal` mean excluded: there is a functional. `PrimalFeasibleJumpDetected` means allowed |
| `start` | `cold`, the checkpoint, or `warm_start` for the end of the solve before |
| `primalObjective` | with `PrimalFeasibleJumpDetected`, and a program without an objective, always negative (below the constant of the objective): only then does a solution of the primal equations rule out a functional. With `PrimalFeasible`, from `--findPrimalFeasible`, look at the sign yourself |
| `primalError`, `dualError` | the solver's errors as in `out.json`. For a request without an answer, these can be from before the last step |
| `M` | M for the functional α of the solve, with α·normalization = 1, in the units of the input's matrix. Use it if the answer is *excluded* |
| `P` | the matrix dual to M, in the same units: the sum of λλᵀ in the solution. Divided by -`primalObjective` it is normalized to the contribution of the normalization vector (usually the identity operator). Use it if the answer is *allowed* |

The oracle reads the selected block's single positive sample weight from
`pmp_info.json` before the first request. It removes that factor from `M`
and applies it to `P`. Keep this file with the SDP.

- **A cut.** If the answer is excluded, so is every vector with λᵀ `M` λ ≥ 0. This must be true for the center of the request.
- **The next vector to try,** if the answer is allowed: `P` w / (wᵀ `P` w), where w is a vector with w·center = 1 and w·axis = 0
  for each axis. It always is in the ellipsoid.
- Give both `--detectPrimalFeasibleJump` and `--detectDualFeasibleJump` for a program without an objective. Otherwise a solve needs
  many more iterations, and one that is allowed ends without an answer.
- Each reply replaces the reports in `--outDir`. Across replies the oracle keeps the last two
  binary generations it wrote in `--checkpointDir`. Files from earlier runs stay in place.

### Errors and the end

- A line that isn't a request has the reply `{"number":3,"error":"axes[1] has 2 components, not 3"}`, and the program goes on.
- If the last line has no line break, treat it as no reply and send the request again on the next start.
- If a request has no answer (`"answered":false`), the program saves its state as `sdpb` does and ends. To go on, start `ope_oracle` again
  with `-i <checkpointDir>`, and send this request again and those after it. After `HigherPrecisionNeeded`, give a higher
  `--precision` and [`-i <checkpointDir>/higher_precision/iterate`](#retrying-a-solve-at-higher-precision).
- The state after `MaxComplementarityExceeded` is no use as a start: its mu is above `--maxComplementarity`, so every solve from it ends
  at once with the same reason, also for another request. The program takes it up without `-i` too, if it is in `--checkpointDir`.
- `MaxComplementarityExceeded` can come after many *allowed* answers in a row, and doesn't mean that something is wrong with the request:
  each solve starts from the end of the one before, and X can grow with every *allowed*. In a small example (derivative order 2) it came
  after 55 in a row. *excluded* makes X smaller again. No answer was wrong. Go on as follows.
  (A change to `ope_oracle` that avoids it is known, but isn't built: after *allowed*, start the next solve from the last point before
  that answer. In a trial mu then stayed where it was over 100 in a row. It needs memory for one more copy of x, X, y, Y.)
- A cold start can help if a request had `"start"` other than `cold` and ended with `MaxComplementarityExceeded`, `PrimalStepTooSmall`
  or `DualStepTooSmall`: the state that it started from can be the reason. `ope_oracle` doesn't try that by itself. Start it with
  `-i ''`, also if `--checkpointDir` has a state, and send the request again.
- Before a long search, send one request and look at the line `Estimated memory needed per node` in the log. It is written when the
  solve of the first request starts. The use can grow above it, and if a node runs full, the program is killed without a reply. The
  state after the last answer is in `--checkpointDir`.
- `--maxRuntime` counts from the start of the program, including idle time.
  The oracle checks the deadline when a valid request arrives. An answer already reached at the deadline is returned. Close the input
  stream to release an idle solver. `--maxIterations` applies to each request.
- After SIGTERM the exit code is 15, also while the program waits for a request. The same happens if the program that reads the replies
  goes away. A launcher can hide that. To stop the program then, send SIGTERM to the `ope_oracle` processes or the job step, not to
  `mpirun` or `srun` (see "Stopping a solve" above).
- At the end of the input the exit code is 0. If the input ends inside a line, it is 1.

## Solving SDPA problems

`sdpb` can also solve general (non-polynomial) semidefinite programs in the SDPA format,
which is used e.g. by [SDPA](http://sdpa.sourceforge.net/), [SDPA-GMP](https://github.com/nakatamaho/sdpa-gmp)
and the [SDPLIB](../test/data/SDPLIB/README.md) collection of test problems.
Pass the file to `-s [--sdpDir]` instead of the `sdp` directory created by `pmp2sdp`:

    mpirun -n 4 build/sdpb --precision=512 -s problem.dat-s -o out -c ck

The file extension selects the format:

- `.dat-s`: sparse format, see [SDPA sparse format](../test/data/SDPLIB/README.md#sdpa-sparse-format).
- `.dat`: dense format, where each matrix is written in full, e.g. `{ {1, 2}, {2, 3} }`.
- `.dat-s.gz`, `.dat.gz`: the same formats, compressed with gzip.

As in SDPA, the problem is:

- Primal: minimize $c_0 + \sum_{i=1}^m c_i x_i$ over $x \in \mathbb{R}^m$, such that $X = \sum_{i=1}^m F_i x_i - F_0 \succeq 0$.
- Dual: maximize $c_0 + F_0 \bullet Y$ over $Y \succeq 0$, such that $F_i \bullet Y = c_i$ for $i=1,\dots,m$.

The matrices $F_i$ are block diagonal. A negative block size in the input denotes a diagonal block;
SDPB splits it into $1\times 1$ blocks.

**Constant objective term.** The standard SDPA format has no constant term, so $c_0=0$ by default.
SDPB adds an extension: to set $c_0$, add a comment line `"sdpb.objectiveConst <value>"`
(or `* sdpb.objectiveConst <value>`) among the comment lines at the beginning of the file, e.g.

    "Example 1: mDim = 3, nBLOCK = 1, {2}"
    "sdpb.objectiveConst -0.1"
       3  =  mDIM
       ...

Other SDPA solvers ignore this line, since it is a comment.
See [example1.dat](../test/data/end-to-end_tests/sdpa/example1-objective-const/input/example1.dat).

**Output.** `out.txt` and `out.json` have the same fields as for SDPB problems, except `primalErrorMatrix` and
`primalErrorVector`.
`primalObjective` is $c_0 + \sum_i c_i x_i$, and `dualObjective` is $c_0 + F_0 \bullet Y$.
The `--writeSolution` option accepts:

- `x`: the vector $x$, written to `x.txt`.
- `X`, `Y`: the matrices $X$ and $Y$, one file per block: `X_matrix_0.txt`, `X_matrix_1.txt`, etc.
  Block indices start from 0. A diagonal block is split into $1\times 1$ blocks, and each of them is written to a separate file.

The default is `--writeSolution=x`. `y` and `z` are not available for SDPA problems.

**Without an objective.** If $F_0 = 0$, a primal feasible point shows that there is no dual feasible one only if
$\sum_i c_i x_i < 0$. If $c = 0$, a dual feasible point shows that there is no primal feasible one only if $F_0 \bullet Y > 0$. With
`--detectPrimalFeasibleJump` and `--detectDualFeasibleJump`, `sdpb` ends the solve only once this is so.

**Other options.** All solver options (`--precision`, thresholds, `--initialMatrixScalePrimal`, `--maxIterations`,
`--maxMemory` etc.) have the same meaning as for SDPB problems. Checkpoints work in the same way.
`approx_objective` and `spectrum` work only with SDPB problems created by `pmp2sdp`.

**Memory.** The solver stores the nonzero upper triangle of each symmetric constraint.
It adds the blocks' contributions to the upper triangle of the Schur complement $S$ one range of columns at a time.
Each process reuses one buffer of $m w$ numbers for $m$ variables and range width $w$.
A number takes $b=8(1+L)$ bytes, where $L$ is the kernel's word count ($b=48$ at 256 bits in the default build).

The target for this buffer is one fifth of the smaller of `--maxMemory` and available memory at startup,
divided among the processes on the node. If available memory is unknown, only the specified limit applies.
The solver uses the smallest target across processes.
If $b m^2$ fits, it takes all columns. Otherwise it uses the fewest ranges that fit, rounding the capacity down
to whole tiles of 64 columns (at least one tile). It uses the smallest uniform tile width for that many ranges, shortening the
last range. For example, at 256 bits with `--maxMemory=160G` and at least that much available and two processes per node,
up to 18,918 variables fit in one range. For 20,000 variables the width is 10,048 and for 40,000 it is 8,000.

This is a target for the buffer, not a limit on the solve. The distributed factor and its residues still need
storage proportional to $m^2$ across all processes. For a block of order $n$ and $T$ threads, each process also
forms one full $n$ by $n$ product per thread. The sums need batches of up to $2T+32$ numbers and their
residues per upper-triangle position used in the block, plus residues for its nonzeros.
For $z$ nonzeros across the constraints of this block, the scratch estimate in units of one solver
number is $T n^2 + 4(2T+32)\min(n(n+1)/2,z) + 3z$. Including the guard word, the reserved residue array uses 140 bytes per nonzero
at 256 bits and 324 at 768 in a default build, before allocator rounding.
Processes sharing a large block each store its constraints. Adding nodes spreads the factor, but does not split
the storage of a single block. Lowering `--maxMemory` can reduce the column buffer at the price of
preparing blocks more often and summing more terms for constraints of unequal sparsity.
The solver reserves space for all the nonzeros of a block in every range so that it can reuse the same residue array.
If a few large dense blocks exhaust memory, try more nodes or fewer processes per node for a replicated block.
If any constraint is nonzero, the current time estimate always selects sums over nonzeros and a memory warning does not change that choice.
With many dense constraints spread over several blocks, forming $S=P^T P$ from the transformed constraints in $P$ can be faster
and use less memory, but narrow column ranges can erase the gain by forcing repeated computation of columns of $P$.

**When the precision is too low.** SDPB ends with `higher precision needed` and exit code 0, as for an SDPB problem, but
writes no request and no iterate for a retry. Solve again with a higher `--precision`.

**Without an objective.** If $F_0 = 0$, a primal feasible point proves that there is no dual feasible one only if
$\sum_i c_i x_i < 0$. If $c = 0$, a dual feasible point proves that there is no primal feasible one only if $F_0 \bullet Y > 0$. With
`--detectPrimalFeasibleJump` and `--detectDualFeasibleJump`, `sdpb` ends the solve only once this is so.

**When a solution is optimal.** For SDPA problems, `sdpb` compares the primal error, the dual error and the duality gap
with their thresholds, and nothing else. For SDPB problems it does more: it also takes the size of the problem's numbers
and the rounding errors into account, and computes the errors a second time, more accurately, before it reports a
solution as feasible or optimal.

## Running approx_objective

Given an optimum of one SDP, `approx_objective` estimates the optimum
of a nearby SDP through second order in the changes to the objective
constant, `b`, `c` and `B`. Keep the bilinear bases `A`, block order and
coordinates of the variables fixed. Keep the same input normalization because a matrix multiplied by 1000 is a large change of `B`.

Solve the base SDP to optimality with `--writeSolution=x,y,X,Y`. Use the
same precision for the estimate. Keep the text solution and `out.txt`
together. `out.txt` has to say `found primal-dual optimal solution`: the
program refuses a solve that ended in another way. The program compares
both objectives and the largest absolute residuals with the saved
values, allowing for rounding in the sums. It prints the comparison on
standard error and refuses an inconsistent solution. This checks the
point, so two problems with the same optimum and residuals can both
pass. For just the linear term, use `--linear`. Only `x,y` are needed
and the only residual checked is `b - B^T x`.

For example, from the source directory, on one process each:

    build/pmp2sdp --precision=1024 -i test/data/approx_objective/test_approx_objective.xml -o build/nearby
    base=build/base_sdp
    build/pmp2sdp --precision=1024 -i test/data/end-to-end_tests/1d-old-sampling/input/pmp.xml -o "$base"
    build/sdpb --precision=1024 -s "$base" -o build/base_out --checkpointDir=build/base_ck --dualityGapThreshold=1e-60 --writeSolution=x,y,X,Y
    build/approx_objective --precision=1024 --sdp "$base" --solutionDir build/base_out --newSdp build/nearby

The default `--solutionDir` is the path of `--sdp` with `_out` appended.
Launch `approx_objective` as you would [launch sdpb](#running-sdpb).
The process counts may differ. The program factors the Schur complement
once from the saved point at full precision. This costs about one solver
iteration. For several perturbations, give `--newSdp` a null-separated
list of SDP paths in a file ending in `.nsv`. Relative paths in the
list are relative to its directory. All estimates in the list share the
factors. The program ignores old factor files and no longer accepts
`--writeSolverState`.

The output is a JSON list with each element including the location of
the new SDP, the approximate objective, and the first and second order
terms. There is a [JSON schema](json_schema/approx_objective_schema.json)
describing the format.

The objective can be surprisingly sensitive to small changes,
so the first and second order terms should give you an idea of how
accurate the approximation is.  In general, the first order term
`d_objective`, should be smaller than `objective`.  Also, the second
order term `dd_objective` should be similar in size to the square
of `d_objective` scaled by `objective`.

    dd_objective ~ (d_objective / objective)²

If this is not the case (e.g. `dd_objective > d_objective`), then the
approximate objective is probably inaccurate.

The second order term also needs a well converged solution.  In two
small test problems, its relative error was about the fourth root of
the duality gap: with the default `--dualityGapThreshold=1e-30`,
`dd_objective` had 7 to 9 correct digits, and `d_objective` about 25.
For more digits, run `sdpb` with a smaller `--dualityGapThreshold`.
This may need a higher `--precision`.

If the linear approximation is accurate enough for you, you can use
the `--linear` option.  This avoids the one-time cost of an expensive
solve.  Also, it only requires the solutions for `x` and `y`, which
SDPB writes out by default.

## Computing the spectrum

Another thing that you can do now that you have a solution is to extract the spectrum.
As a simple example, extracting the spectrum from the toy example would be

    mpirun -n 4 build/spectrum --pmpInfo=test/data/end-to-end_tests/1d/output/sdp/pmp_info.json --output=test/out/spectrum/1d/pmp.json/spectrum.json --precision=768 --solution=test/data/end-to-end_tests/1d/output/out --threshold=1e-10

This will output the spectra into `test/out/spectrum/1d/spectrum.json` and should look like

```
[
  {
    "block_path": "test/data/end-to-end_tests/1d/input/pmp.json",
    "zeros": [
      {
        "zero": "1.04249678571815812098400651940402588551817464537296262014475782848711468517831729605366065940294278580341286805477340769648758871722958945799926776073918390590815495720242896470413021851113098588836134728703346283",
        "lambda": [
          [
            "1.54694357833877357195864820903901116949337414099884811266823030281476233526526217385572091950844480308078719637826381700862165648847084444755689823793327877973940615930065072306902959073017284495666199126761059837"
          ]
        ]
      }
    ],
    "error": "2.61558507636706998768268589785574818292702184050960721508531240370407569660416817267708593353995302214421134564309862375671483311967442639952542078221319922448465353968305149652407922145661156680520217679074769755e-26"
  }
]
```
    

It is a json file with arrays of zeros. There is a [JSON schema](json_schema/spectrum_schema.json)
describing the format.

The options are described in more detail in the
help text, obtained by running `spectrum --help`.

The spectrum extraction algorithm is described in
[arxiv:1612.08471](https://arxiv.org/abs/1612.08471) (see Appendix A)
and originally implemented in Python, see https://gitlab.com/bootstrapcollaboration/spectrum-extraction.

`"lambda"` in `spectrum.json` is an array of OPE coefficient vectors
(eigenvectors of $V_{j,\tau}$ with non-negligible eigenvalues, see footnote 47 in [arxiv:1612.08471](https://arxiv.org/abs/1612.08471)),
defined as
```math
\vec{\lambda}_{j,x} = \vec{v}_{j,x} / \sqrt{\chi_j^\prime(x)}
```
where $\vec{v}_{j,x}$ is given by Eq. (A.7) in [arxiv:1612.08471](https://arxiv.org/abs/1612.08471)
and $\chi_j^\prime(x)$ is a `reducedPrefactor` from pmp.json (see [SDPB Manual](SDPB_Manual/SDPB-Manual.pdf) for PMP format description).
Note that this definition disagrees with Eq. (A.8) in [arxiv:1612.08471](https://arxiv.org/abs/1612.08471), which is incorrect.

Due to numerical errors, $V_{j,\tau}$ can have small non-zero eigenvalues `~ O(dualityGap) * max_eigenvalue`.
To filter them out, you may use the option `--minEigenvalueRatio`.
By default, `spectrum` will set `--minEigenvalueRatio` to `sqrt(dualityGap)`.

`spectrum` detects zeros by checking conditions like `f(x) / f(x_1) < threshold`.
You may adjust its sensitivity by changing the option `--threshold`. By default, it is set to `sqrt(dualityGap)`.
`spectrum` reads `dualityGap` from `out.json` in the `--solution` directory, or from `out.txt` if there is no `out.json`
(solutions written by older SDPB versions) or `out.txt` is newer (an older SDPB version has run in the directory since;
`spectrum` prints a warning).

If you get several zeros close to each other and want to replace them with a single zero, increase `--minZeroDistance`.

If `spectrum` finds a large unphysical zero, set `--maxZero` to a lower value to exclude it.

## Common issues and workarounds

### SDPB is slow, how many cores should I use for optimal performance?

One process per socket, with as many threads as the socket has cores, is a good choice on one node and on several (see
[above](#running-sdpb)). Communication between nodes costs time, so a small problem can run faster on one node than on
several. Run benchmarks in your environment to find the best number of nodes for your problem.

### SDPB fails with out-of-memory, std::bad_alloc etc.

How to reduce memory usage:

1. Run SDPB on more nodes. Each block belongs to one process, and the matrix Q is distributed over all processes.
2. Decrease `--maxMemory`, e.g. `--maxMemory=60%` or `--maxMemory=64G`. SDPB keeps the memory of its matrices for reuse, up to this limit for each node. Above it, SDPB returns unused memory to the system, which takes some time. By default, the limit is 70% of `MemAvailable` at program start.

SDPB doesn't refuse to use more than the limit if a problem needs it. It then works on fewer blocks at the same time.
Before the first iteration, SDPB prints an estimate of the memory that a node needs, and warns if that is more than `--maxMemory`. The solve continues after the warning. The estimate is rough. With plenty of memory SDPB usually holds more, because it keeps freed memory for reuse.
To print the distribution of blocks and the memory of the SDP and of the solver's state, run SDPB with `--verbosity debug`. `--verbosity trace` also prints the memory of each matrix in every iteration.

### SDPB fails to read large sdp.zip

Sometimes this happens if sdp.zip size exceeds 4GB. You may either regenerate sdp with `pmp2sdp` without `--zip` flag, or unzip sdp manually and pass the resulting folder to `sdpb`:

```
unzip -o path/to/sdp.zip -d path/to/sdp_dir
sdpb -s path/to/sdp_dir <...>
```

### 'not positive definite' or 'A was not numerically HPD' error

`sdpb` stops with the first message if a matrix that has to be positive definite no longer is. The second is an error of
Elemental, which other programs use, for a matrix that is not Hermitian positive definite (HPD).
Try increasing `--precision` and/or precision of your PMP input files.

### 'Illegal instruction' crash

`sdpb` needs a processor with AVX2 and FMA if the machine that built it has these instructions. If your
cluster has older nodes, build SDPB on one of them.

This crash has also been observed when FLINT binaries compiled on one CPU are used on another CPU which does not support some extensions (e.g. AVX).
For example, this may happen in HPC environment when the code is compiled on a login node and used on a compute node.

Workaround: rebuild FLINT, prodiving `--host` option for `configure` script, e.g. `./configure --host=amd64 <...>`.

See more details in https://github.com/davidsd/sdpb/issues/235.

### 'Running out of inodes' error

This may happen on some filesystems if SDP contains too many block files. Run `pmp2sdp` with `--zip` flag to put
everything into a single zip archive.

### OpenBLAS fails to create threads

```
OpenBLAS blas_thread_init: pthread_create failed for thread 15 of 32: Resource temporarily unavailable
```

The threads of the BLAS library are of no use to SDPB's programs. (`sdpb` has its own threads, which these settings don't
change.) Disable them by setting environment variable
```
export OPENBLAS_NUM_THREADS=1
```
and/or
```
export OMP_NUM_THREADS=1
```
