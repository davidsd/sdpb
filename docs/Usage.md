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

## Running SDPB.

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
One process per core, as for SDPB 3.1.0 and earlier, gives the same results, but it is slow and needs more memory.
(`pmp2sdp` is different: it runs with one process per core.)

The documentation for your HPC system will tell you how to write a
batch script and invoke MPI programs.
Note also that usually you have to **load modules** on your HPC before running SDPB. You can find the corresponding
command in installations instructions for your HPC (see [docs/site_installs](site_installs) folder). For example,
on [Expanse](site_installs/Expanse.md) this command reads

    module load cpu/0.15.4 gcc/10.2.0 openmpi/4.0.4 gmp/6.1.2 mpfr/4.0.2 cmake/3.18.2 openblas/dynamic/0.3.7


If different runs have the same block structure, you can also reuse
checkpoints from other inputs. For example, if you have a previous
checkpoint in `test/out/test.ck`, you can reuse it for a different input
in `test/data/sdp2.zip` with a command like

    build/sdpb --precision=1024 -s test/data/sdp2.zip -i test/out/test.ck

A binary checkpoint can only be read with the same `precision` and by the same number of processes.
The number of threads can differ.
A text solution with all of x, y, X and Y (`--writeSolution=x,y,X,Y`) can also be read with `-i`, by any number of processes.

Binary checkpoints of SDPB 3.1.0 and earlier can't be read. To go on from one, load it with that version, write a text
solution, and pass its folder with `-i`. Don't leave the old binary files in this folder: SDPB looks for binary
checkpoints first. Pass a new folder with `-c`, too. In the old one, files of the old checkpoint would remain beside the
new ones, and SDPB would stop at them when it restarts.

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
  is one): up to rounding errors, this shows that there is none. `PrimalFeasible`, from `--findPrimalFeasible`, says only that
  there is a primal feasible point. It shows that there is no y only if `primalObjective` is negative. In the same way, if
  c = 0, `--detectDualFeasibleJump` ends the solve only once `dualObjective` is positive (above the constant).
- The objectives and errors are strings with all digits of SDPB's precision; a JSON number would usually be read as
  a double.
- `primalError` is the larger of `primalErrorMatrix` and `primalErrorVector`, the errors of the two primal
  constraints: $\max|P|$ with $P = \sum_p A_p x_p - X$, and $\max|p|$ with $p = b - B^T x$ (`P-err` and `p-err` in the
  log and in `iterations.json`). SDPA problems have only `primalError`.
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

## Running approx_objective

Given an optimum of one SDP, `approx_objective` estimates the optimum
of a nearby SDP through second order in the changes to the objective
constant, `b`, `c` and `B`. Keep the bilinear bases `A`, block order and
coordinates of the variables fixed.

Solve the base SDP to optimality with `--writeSolution=x,y,X,Y`.
Use the same precision for the estimate. Check that `out.txt` reports
a primal-dual optimum. For the linear term alone, use `--linear` and
save only `x,y`.

For example, from the source directory, on one process each:

    build/pmp2sdp --precision=1024 -i test/data/approx_objective/test_approx_objective.xml -o build/nearby
    base=build/base_sdp
    build/pmp2sdp --precision=1024 -i test/data/end-to-end_tests/1d-old-sampling/input/pmp.xml -o "$base"
    build/sdpb --precision=1024 -s "$base" -o build/base_out --checkpointDir=build/base_ck --dualityGapThreshold=1e-60 --writeSolution=x,y,X,Y
    build/approx_objective --precision=1024 --sdp "$base" --solutionDir build/base_out --newSdp build/nearby

The default `--solutionDir` is the path of `--sdp` with `_out` appended.
Launch `approx_objective` as you would [launch sdpb](#running-sdpb).
The process counts may differ. The program factors the Schur complement
once from the saved point. This costs about one solver
iteration. For several perturbations, give `--newSdp` a null-separated
list of SDP paths in a file ending in `.nsv`. Relative paths in the
list are relative to its directory. All estimates in the list share the
factors. The program ignores old factor files and no longer accepts
`--writeSolverState`.

The output is a JSON list with each element including the location of
the new SDP, the approximate objective, and the first and second order
terms. There is a [JSON schema](json_schema/approx_objective_schema.json)
describing the format.

Check that the successive terms decrease in magnitude and compare with
a full solve when the perturbation is large. For a better approximation
of the quadratic term, decrease `--dualityGapThreshold` in the base solve.
This may require more precision.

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
