# Experimental branches and pull requests

*Last updated: 4 December 2026.*

Options and a GPU backend for SDPB, `pmp2sdp` and `spectrum`, offered as pull requests against `master` before they
are reviewed and merged; they may change or be withdrawn. Options are off by default, and with them off the output
is byte-identical to `master`'s (SDPB's nmax = 6 test problem, 1 and 4 ranks) unless the table says otherwise. The
exception is [the chain](#the-chain-cpu-combined-and-the-branches-stacked-on-it): its branches change sdpb's default
behaviour on purpose, and from `cpu-recipe-behaviour` up the CPU methods of the tables below are on without any option.
Every branch passes SDPB's test suite and adds tests of its own. Until a branch has a human review, compare it with
`master` on a problem whose answer you know before relying on it.

## Credit

You may use these branches **on the condition that you credit the people in the Contributors column of each
branch you use and of every branch it is built on** (its Base, and the Base's bases: each row lists only the people
whose work went into that branch itself), in the acknowledgements or wherever your field
credits software, and cite SDPB as its [Attribution](../Readme.md#attribution) section asks, naming the branch
(e.g. "the `cpu-mm-trsm` branch of SDPB, davidsd/sdpb#NNN").

## Branches

A branch contains its Base, and the Base's bases. Options are explained in `--help` on each branch and in its
pull request, which also says how it was checked.

### `sdpb`: speed and memory on CPUs

| Branch | PR | What it does | Turned on by | Base | Contributors | Human review |
|---|---|---|---|---|---|---|
| `cpu-mm-trsm` | [#311](https://github.com/davidsd/sdpb/pull/311) | each Schur complement block's Cholesky factor L and the solve L⁻¹B (B the free variable matrix) by exact multimodular arithmetic (integers modulo many primes, multiplied with BLAS). Not bitwise: results differ from `master`'s within a proven error bound | `--multimodularTrsm`; the behaviour, without the option, from `cpu-recipe-behaviour` | `master` | Vasiliy Dommes (the multimodular method of `bigint_syrk`, which it extends); David Simmons-Duffin | none yet |
| `cpu-mm-cholesky-q` | [#312](https://github.com/davidsd/sdpb/pull/312) | the Cholesky decomposition of Q by multimodular arithmetic. Not bitwise; its accuracy not yet checked independently | `--multimodularCholeskyQ <panel>`; the behaviour, without the option, from `cpu-recipe-behaviour` | `cpu-mm-trsm` | Vasiliy Dommes (the multimodular method of `bigint_syrk`, which it reuses); David Simmons-Duffin | none yet |
| `cpu-q-solve-options` | [#313](https://github.com/davidsd/sdpb/pull/313) | Q's solves and Cholesky on many nodes: solves on fewer ranks, node-shared diagonal blocks, a solve cache. Bitwise except `--qSolveRanks`, which changes the iterates at working precision | `--qSolveRanks`, `--qCholeskyNodeDiag`, `--qCholeskyNodeFactor`, `--qSolveCache`; the behaviour, without the option, from `cpu-recipe-behaviour` | `cpu-mm-cholesky-q` | Vasiliy Dommes (the multimodular method of `bigint_syrk`, which it builds on); David Simmons-Duffin | none yet |
| `cpu-q-syrk-paths` | [#314](https://github.com/davidsd/sdpb/pull/314) | faster paths of Q's BigInt syrk on many nodes | `--batchCrt`, `--batchResidues`, `--residuesNoClear`, `--residuesStarVR`; the behaviour, without the option, from `cpu-recipe-behaviour` | `cpu-q-solve-options` | Vasiliy Dommes (`bigint_syrk`, which it speeds up); David Simmons-Duffin | none yet |
| `cpu-grouped-syrk` | [#329](https://github.com/davidsd/sdpb/pull/329) | Q = PᵀP (P = L⁻¹B) taken by groups of rows of P that have the same nonzero columns, over those columns only: P's exact zeros are skipped, and Q is the same bit for bit. 1.26× per iteration at nmax = 18 on 4 nodes and 1.25× at nmax = 26 on 16, against the same build without the option; none at nmax = 14, where most of P is nonzero. No memory saved | `--groupedSyrk`; the behaviour, without the option, from `cpu-recipe-behaviour` | `cpu-q-syrk-paths` | Vasiliy Dommes (`bigint_syrk`, which it speeds up); David Simmons-Duffin | none yet |
| `cpu-sparse-b` | [#315](https://github.com/davidsd/sdpb/pull/315) | the free variable matrix B stored by its nonzeros (memory) | `--sparseB`; the behaviour, without the option, from `cpu-recipe-behaviour` | `cpu-mm-trsm` | David Simmons-Duffin | none yet |
| `lab/pub3-step-length-double` | [#338](https://github.com/davidsd/sdpb/pull/338) (replaces #332) | each block's smallest eigenvalue for the step lengths in double, with SDPB's multiprecision eigenvalue only for a block whose double value could move the step length by more than a tolerance. About 7% less time per iteration at 832 bits and 9% at 320 on sdpb-test-04 (2 nodes, with the CPU stack's options on in both arms); 14% on sdpb-test-02 at 320 bits on `master` alone. Not bitwise: the iterates agree with the default's to about 14 digits at 832 bits and 11 at 320 (the accuracy of a double step length), with the same verdict and iteration count in a whole solve. Merge [#331](https://github.com/davidsd/sdpb/pull/331) first: low-precision runs need its z.txt fix | `--stepLengthDouble` (`--stepLengthDoubleTol`, default 1e-10; `--stepLengthCheck` for testing); the behaviour, without the option, from `cpu-recipe-behaviour` | `master` | Antoine Tilloy ([SDPviBe](https://github.com/AntoineTilloy/SDPviBe)'s checked float64 step lengths, which the GPU backend took and this branch brings to CPUs: the error bound and the tolerance that decide when double is enough); David Simmons-Duffin | none yet |

### `sdpb`: GPU backend

| Branch | PR | What it does | Turned on by | Base | Contributors | Human review |
|---|---|---|---|---|---|---|
| `gpu-core` | [#319](https://github.com/davidsd/sdpb/pull/319) | the device library `src/gpu` (CUDA): exact multiprecision products on INT8 tensor cores, block Cholesky | its own build (SDPB's build is untouched) | `master` | Antoine Tilloy ([SDPviBe](https://github.com/AntoineTilloy/SDPviBe), the prototype of the backend, whose algorithms and code it adapts; `docs/GPU_backend_credits.md` on the branch lists what came from where); David Simmons-Duffin (asked for a GPU backend inside SDPB with SDPviBe as its prototype) | none yet |
| `gpu-solver` | [#320](https://github.com/davidsd/sdpb/pull/320) | whole SDPB iterations on one GPU (about 20× per iteration at nmax = 14 on one H200, against SDPB on 5 nodes × 124 ranks), at `--precision` 831 to 862 bits only (`gpu-general-l` adds others) | build with the GPU backend, then `sdpb --gpu` | `gpu-core` | Antoine Tilloy (SDPviBe's solver, which it follows: blocks batched by size, the "lean" mode without a stored P); Zechuan Zheng (the partial-sum matrix-vector products, the sparse storage of B, and the extension of the lean mode to SDPs that fit on the GPU, from his GPU work on SDPviBe); David Simmons-Duffin | none yet |
| `gpu-distributed-q` | [#321](https://github.com/davidsd/sdpb/pull/321) | Q distributed over the GPUs of a node (memory) | `mpirun -n G sdpb --gpu` for G GPUs, with NCCL | `gpu-solver` | Zechuan Zheng (his tiled Q); David Simmons-Duffin | none yet |
| `gpu-general-l` | [#322](https://github.com/davidsd/sdpb/pull/322) | GPU kernels for `--precision` from 704 to 1216 bits | `--gpu --precision ...` | `gpu-distributed-q` | David Simmons-Duffin | none yet |
| `gpu-resident` | [#323](https://github.com/davidsd/sdpb/pull/323) | resident mode on the GPU | `--gpu --controlDir` | `gpu-general-l` and `cpu-resident` (as of 11 November, before its refresh) | David Simmons-Duffin | none yet |
| `gpu-multinode` | [#324](https://github.com/davidsd/sdpb/pull/324) | Q distributed across nodes | `sdpb --gpu` on several nodes | `gpu-resident` | David Simmons-Duffin | none yet |
| `gpu-fast-q` | [#326](https://github.com/davidsd/sdpb/pull/326) | faster Q on several GPUs, the same results bit for bit: P's residues formed once per rank instead of once per tile, matrix-vector products split over more threads (exact sums), and Q = PᵀP taken by groups of rows with the same nonzero columns. About 1.8× per iteration at nmax = 22 on two H200s, 1.5× on eight; 1.6× at nmax = 18 on two; ~2% on one GPU. Uses ~15 GB more device memory per GPU at nmax = 22 | on by default with `--gpu`; `SDPB_GPU_STRUCTURED_Q=0 SDPB_GPU_Q_SINGLE_PASS=0 SDPB_GPU_GEMV_MIN_TERMS=256 SDPB_GPU_Q_BASE=256` restore the earlier path (see `src/gpu/README.md`) | `gpu-multinode` | Zechuan Zheng (the partial-sum matrix-vector products, which it splits further); David Simmons-Duffin | none yet |
| `gpu-sdpa` | [#336](https://github.com/davidsd/sdpb/pull/336) | SDPA-format input (`.dat-s`: dense, sparse or gzip-compressed, with the existing SDPA grammar and objective-constant convention) solved on the GPU backend, one MPI rank per GPU on a single node. The constraint matrices stay sparse on the device; the Schur complement is assembled from the transformed constraints and handed to the GPU stack's multiprecision factorization, solves and step lengths. Checked on one H100: a 3,410-constraint SDPA problem at 768 bits reaches primal-dual optimality in 73 iterations as an earlier single-GPU SDPA solver does, both objectives agreeing to 25 digits and the solution files byte for byte; about 4.3 s per iteration. Sparse input is parsed on `OMP_NUM_THREADS` threads (dense input still serially). Only one GPU has been tested | `sdpb --gpu -s problem.dat-s` (CPU execution stays the default) | `gpu-fast-q` | Vasiliy Dommes (the SDPA solver and its multimodular Schur construction, which the driver follows); Antoine Tilloy ([SDPviBe](https://github.com/AntoineTilloy/SDPviBe)'s running column maxima and headroom, used for the streamed Gram alignment); Zechuan Zheng (the partial-sum matrix-vector product, adapted for the sparse constraint products, and his streaming Schur construction, which informs releasing the transformed constraints after accumulation); David Simmons-Duffin | none yet |

### `sdpb`: new options

| Branch | PR | What it does | Turned on by | Base | Contributors | Human review |
|---|---|---|---|---|---|---|
| `initial-seed` | [#304](https://github.com/davidsd/sdpb/pull/304) | a cold start built from the SDP's own rows (fewer iterations on cold calls) | `--initialSeed=rows` | `master` | David Simmons-Duffin; Zechuan Zheng (the finding that equilibrated sample scalings cut SDPB's iteration counts, which this cold start grew out of) | none yet |
| `cpu-resident` | [#316](https://github.com/davidsd/sdpb/pull/316) | resident mode: sdpb stays running between the calls of a scan and reads commands from a directory (protocol: `src/sdpb/resident/Readme.md`) | `--controlDir` | `cpu-sparse-b` and `pmp2sdp-reuse-sdp` | David Simmons-Duffin (proposed it: a scan mode inside sdpb, so that it never exits between calls) | none yet |

### `pmp2sdp` and `spectrum`

| Branch | PR | What it does | Turned on by | Base | Contributors | Human review |
|---|---|---|---|---|---|---|
| `pmp2sdp-pmp-info-gatherv` | [#305](https://github.com/davidsd/sdpb/pull/305) | `pmp_info.json` collected exactly, the same on any number of ranks | always on (**changes `pmp_info.json`** written on more than one rank: before, some prefactors were rounded) | `master` | David Simmons-Duffin | none yet |
| `pmp2sdp-reuse-sdp` | [#310](https://github.com/davidsd/sdpb/pull/310) | reuse the blocks of unchanged input files from a previous SDP | `--reuseSdp <sdp>` | `pmp2sdp-pmp-info-gatherv` | David Simmons-Duffin | none yet |
| `pmp2sdp-nodes-at-infinity` | [#317](https://github.com/davidsd/sdpb/pull/317) | interpolation conditions at x = ∞ for reduced prefactors. **Offered for discussion: not shown to be useful** | `--reducedPrefactorNodesAtInfinity M` | `master` | David Simmons-Duffin | none yet |
| `spectrum-zero-test` | [#318](https://github.com/davidsd/sdpb/pull/318) | a second, local test of which minima are zeros | `--zeroTest curvature` (the default stays `geometricMean`) | `master` | Vasiliy Dommes (raised the problem with spectrum's zero test, gave the test cases and suggested approaches); David Simmons-Duffin (chose to keep the default) | none yet |
| `lab/pub4-two-set-encoding` | [#333](https://github.com/davidsd/sdpb/pull/333) | two sets of points: the polynomials stay defined at the sample points, and each block's SDP is written at a second set of encoding points. The polynomial program and its optimum are the same; the SDP is better conditioned, so it can need fewer iterations or less precision. At nmax = 14 (one excluded point of the 3d Ising bootstrap with the stress tensor) 60 iterations at 320 bits against the default's 106 at 832, about 3.2× a whole call (1.7× against the default at 320 bits, where it passes marginally); at nmax = 22 no precision gain (512 bits, as the default), 128 iterations against 184. With the option on, the objective equals the default's to working precision, not byte for byte. With the option off, one change remains, a fix: `spectrum`'s zero test for constant (degree-0) blocks now uses the reduced prefactor at the block's point instead of its stored sample scaling, which removes a spurious zero when a PMP supplies its own scalings (as XML PMPs and SDPB's dfibo test do); PMPs whose constant blocks have scaling 1 are unaffected. Merge [#331](https://github.com/davidsd/sdpb/pull/331) first: at low precision `master` can write a z.txt with n·z far from 1 | `--encodingPoints functionalMatched` (or `chebyshev`, `file`; see `docs/Two_Set_Encoding.md` on the branch) | `master` | David Simmons-Duffin (the idea: one set of points for approximating the blocks, another for encoding the SDP) | none yet |

### The chain: `cpu-combined` and the branches stacked on it

One stack of 21 branches, from `cpu-combined` (which merges the CPU, `pmp2sdp` and `spectrum` branches above on
current `master`) up to `sdp-points`, each based on the row before it. Most are rewritten
behaviour rather than new options; their reference paths, for tests only, are reached through the environment
variable `SDPB_TEST_HOOKS` (an unknown name stops the run). "Bitwise" means: every output and checkpoint file
equal to the base's, byte for byte, on SDPB's nmax = 6 test problem at 1 and 4 ranks. The measurements are those
of each PR (3d Ising with the stress tensor at derivative order nmax, on 128-core nodes), where their sizes and
caveats are given.

| Branch | PR | What it does | Turned on by | Base | Contributors | Human review |
|---|---|---|---|---|---|---|
| `cpu-combined` | [#339](https://github.com/davidsd/sdpb/pull/339) | **merges only**, no new code: `cpu-grouped-syrk` with `cpu-resident` (and its bases `cpu-sparse-b`, `pmp2sdp-reuse-sdp`, `pmp2sdp-pmp-info-gatherv`), `lab/pub3-step-length-double`, `lab/pub4-two-set-encoding`, `sdpb-decision-stop`, `sdpb-reconstruct-xymu`, `spectrum-zero-test` and `pmp2sdp-nodes-at-infinity`, on current `master`, with the merge resolutions listed in its PR. Every option still off; with them off, bitwise `master`'s. `--encodingPoints` with `--reducedPrefactorNodesAtInfinity` is refused. `initial-seed` is not in it | the options of the branches it merges | `cpu-grouped-syrk`, merging `cpu-resident`, `lab/pub3-step-length-double`, `lab/pub4-two-set-encoding`, `sdpb-decision-stop`, `sdpb-reconstruct-xymu`, `spectrum-zero-test`, `pmp2sdp-nodes-at-infinity` | David Simmons-Duffin (the merge) | none yet |
| `sdpb-buffered-json-reads` | [#340](https://github.com/davidsd/sdpb/pull/340) | JSON block files read through a 1 MB buffer, B presized while parsing, and decimals longer than the working precision (plus 20 guard digits) cut before GMP converts them: a 4096-bit SDP read at 256 bits 4.7 → 1.5 s a read. A cut value changes at most in its last bit (only when the file has more digits than the precision holds). Introduces `SDPB_TEST_HOOKS`, the one environment variable through which the chain's tests reach reference paths | always on (reference: `SDPB_TEST_HOOKS=full_input_digits`) | `cpu-combined` | David Simmons-Duffin | none yet |
| `sdpb-block-map-from-sizes` | [#341](https://github.com/davidsd/sdpb/pull/341) | **changes default behaviour:** with no `block_timings`, the blocks are distributed by a cost from their sizes instead of a 2-iteration timing run, with a balanced layout, so repeated runs on several ranks are bit-identical. A warm-started call 1.50× faster without the timing run; at nmax = 18 the size map is within 0.4% of a measured map a row. A given `block_timings` is used as before | always on | `sdpb-buffered-json-reads` | David Simmons-Duffin | none yet |
| `cpu-fixed-width` | [#342](https://github.com/davidsd/sdpb/pull/342) | below 960 bits, the block-local stages of an iteration (bilinear pairings, Schur complement, search direction, X and Y Choleskys, products and constraint sums) on fixed-width floats with an exact accumulator, each entry rounded once. A whole nmax = 14 call at 320 bits 0.86× the time. **Not bitwise:** agrees with El's path to ≥ 27.95 digits at nmax = 10, 320 bits, but not always at least as accurate (an entry 2^−500 below its row is lost at 6 limbs) | always on below 960 bits (reference: `SDPB_TEST_HOOKS=no_fixed_width`) | `sdpb-block-map-from-sizes` | David Simmons-Duffin | none yet |
| `cpu-shared-block-solve` | [#343](https://github.com/davidsd/sdpb/pull/343) | with `--multimodularTrsm`, the L⁻¹B solves of Schur blocks on several ranks shared by all ranks of the node through node-shared memory (idle ranks help), and P's residues for Q's syrk taken from the same memory. 0.915–0.921× a row at nmax = 14, 320 bits; 0.895× at nmax = 22 on 8 nodes. Bitwise | `--multimodularTrsm` (the behaviour from `cpu-recipe-behaviour`) | `cpu-fixed-width` | Vasiliy Dommes (the multimodular method of `bigint_syrk`, which it extends); David Simmons-Duffin | none yet |
| `sdpb-kronecker-pairings` | [#344](https://github.com/davidsd/sdpb/pull/344) | El's bilinear pairings (the path above 960 bits) in Kronecker form, using the bases' block structure (for dim = 2, 15k³ and 18k³ multiplications instead of 24k³ and 48k³), and PrimalResidues·Y formed once a step. Measured 5–7% a row when El's pairings were the only ones; unchanged below 960 bits. **Not bitwise** on El's path (summation order) | always on | `cpu-shared-block-solve` | David Simmons-Duffin | none yet |
| `cpu-support-columns` | [#345](https://github.com/davidsd/sdpb/pull/345) | multimodular L⁻¹B skips B's zero columns and the rows above each column's first nonzero: 1.061× a row at nmax = 18. Bitwise | `--multimodularTrsm` (the behaviour from `cpu-recipe-behaviour`) | `sdpb-kronecker-pairings` | Vasiliy Dommes (the multimodular method of `bigint_syrk`, which it extends); David Simmons-Duffin | none yet |
| `cpu-recipe-behaviour` | [#346](https://github.com/davidsd/sdpb/pull/346) | **the CPU methods become the behaviour:** the methods of `cpu-mm-trsm` (with `cpu-shared-block-solve` and `cpu-support-columns`), `cpu-mm-cholesky-q` (panel 64), `cpu-q-solve-options` (32 solve ranks, the node paths), `cpu-q-syrk-paths`, `cpu-grouped-syrk`, `cpu-sparse-b` and `lab/pub3-step-length-double` run without options. Their 14 options are retired: given with the value now used they are accepted, with any other value refused, naming the test hook that replaced them. SDPA input and precisions above 3200 bits fall back to El's paths. Bitwise against the base with all 14 options given | always on (references: test hooks, listed in its PR) | `cpu-support-columns` | David Simmons-Duffin; Vasiliy Dommes and Antoine Tilloy (whose methods, from the branches above, it makes the default) | none yet |
| `cpu-sparse-b-products` | [#347](https://github.com/davidsd/sdpb/pull/347) | B y and Bᵀx over B's stored nonzeros, in El's own order: 1.069× a row at nmax = 18. Bitwise | always on | `cpu-recipe-behaviour` | David Simmons-Duffin | none yet |
| `cpu-dense-b-removed` | [#348](https://github.com/davidsd/sdpb/pull/348) | dense B removed from sdpb; the multimodular test sizes and fake nodes become test hooks; the grouped syrk's input windows first-touched only where read: 1.068× over a warm nmax = 14 point (the first row 10.9 s shorter). Bitwise | always on (`--sparseB` still accepted as retired) | `cpu-sparse-b-products` | David Simmons-Duffin; Vasiliy Dommes (the windows of `bigint_syrk`, whose first touch it limits) | none yet |
| `cpu-flat-storage` | [#349](https://github.com/davidsd/sdpb/pull/349) | the solver's large matrices (L⁻¹B, the Schur complement and its factors, Q, B's values) as flat GMP records instead of `El::BigFloat` arrays (`docs/Flat-storage.md`): node peak memory −31% at nmax = 14 (131.2 → 90.4 GiB), a whole nmax = 18 solve −4.1% in time with 148–150 → 86 GiB a node. Bitwise | always on | `cpu-dense-b-removed` | David Simmons-Duffin; Vasiliy Dommes (`bigint_syrk`, whose inputs it now reads from the records) | none yet |
| `cpu-cholesky-q-node-panel` | [#350](https://github.com/davidsd/sdpb/pull/350) | when Q's ranks are all on one node, the multimodular Cholesky of Q passes each panel through node-shared memory instead of two all-gathers: 0.935–0.943× a steady row at nmax = 14 on one node. Bitwise | always on (one node) | `cpu-flat-storage` | Vasiliy Dommes (the multimodular method of `bigint_syrk`, which it reuses); David Simmons-Duffin | none yet |
| `cpu-fixed-width-gathers` | [#351](https://github.com/davidsd/sdpb/pull/351) | the fixed-width kernels' inputs gathered as limbs, each rank converting only its own entries: 0.95× a steady row at nmax = 14, 0.97× a whole nmax = 18 call. Bitwise | always on | `cpu-cholesky-q-node-panel` | David Simmons-Duffin | none yet |
| `sdpb-resident-client` | [#352](https://github.com/davidsd/sdpb/pull/352) | `sdpb_resident_client`, a drop-in for one `sdpb` call that keeps a resident `sdpb` process between calls and leaves the files a separate `sdpb` run would. Python 3.6+, standard library. No C++ changes | run `sdpb_resident_client` in place of `sdpb` | `cpu-fixed-width-gathers` | David Simmons-Duffin | none yet |
| `pmp2sdp-two-set-start` | [#353](https://github.com/davidsd/sdpb/pull/353) | for a two-set SDP (`--encodingPoints`), each block's start scale written to `control.json` and applied by sdpb on a cold start when b ≠ 0 (a c-bound SDP at 832 bits: 330 iterations against 472 with the best hand-set Ω); the re-encoding's W = L V by the multimodular product (not bitwise El::Gemm's, within a componentwise bound); `--reuseSdp` with `--encodingPoints file`. Default encoding bitwise | `pmp2sdp --encodingPoints ...` (the start scale applies by itself) | `sdpb-resident-client` | David Simmons-Duffin (the two-set encoding); Vasiliy Dommes (the multimodular product, which the re-encoding reuses) | none yet |
| `pmp2sdp-assembled-parts` | [#354](https://github.com/davidsd/sdpb/pull/354) | pmp2sdp reads a positivity part as a *binding*: a plan plus stored block functions combined at exact weights (`docs/Assembled_Parts.md`), built and sampled by the ranks of the group that reads it. Agrees with the written part to 2^−804 normwise; a conversion 80 → 47–58 s. Other input bitwise | `.bind3.json` files in pmp2sdp's input | `pmp2sdp-two-set-start` | David Simmons-Duffin (the generation framework) | none yet |
| `pmp2sdp-streamed-write` | [#355](https://github.com/davidsd/sdpb/pull/355) | each converted block written and released as soon as it is sampled, and only nonzero polynomials sampled: conversion peak memory 101.5 → 74.0 GiB a node at nmax = 14. Bitwise | always on | `pmp2sdp-assembled-parts` | David Simmons-Duffin (the generation framework) | none yet |
| `pmp2sdp-sampled-input` | [#356](https://github.com/davidsd/sdpb/pull/356) | a JSON block may give its polynomials' values on the approximation grid (`sampledValues`) instead of coefficients: a cold nmax = 22 pipeline reached its first solve in 3,592 s instead of 4,225 s. Coefficient input bitwise | `sampledValues` in the PMP's JSON | `pmp2sdp-streamed-write` | David Simmons-Duffin (the generation framework) | none yet |
| `pmp2sdp-no-read-barrier` | [#357](https://github.com/davidsd/sdpb/pull/357) | no global barrier between reading and converting: pmp2sdp 126.4 → 113.3 s and 140.1 → 119.6 s at nmax = 14 (medians; single runs vary by ~15%). Bitwise | always on | `pmp2sdp-sampled-input` | David Simmons-Duffin | none yet |
| `pmp2sdp-linked-reuse` | [#358](https://github.com/davidsd/sdpb/pull/358) | `--reuseSdp` no longer reads the size of each hard-linked block file (a round trip on Lustre): three reuse calls 13.1–20.0 → 6.8–7.3 s a point, with a launcher change. Bitwise | `--reuseSdp` | `pmp2sdp-no-read-barrier` | David Simmons-Duffin | none yet |
| `sdp-points` | [#359](https://github.com/davidsd/sdpb/pull/359) | two programs: `sdp_reencode` moves an SDP written by pmp2sdp to new sample points and carries an SDPB iterate into them (the same point of the same program, so sdpb can resume from it); `sdp_points` chooses every block's points at a given state (from det P / tr adj P) and carries the state, in one command. Needs python-flint for the point rule | `sdp_points`, `sdp_reencode` | `pmp2sdp-linked-reuse` | David Simmons-Duffin | none yet |

## Building

Check out a branch once its PR is open ("—" in the PR column: not yet):

    git clone -b <branch> https://github.com/davidsd/sdpb.git

A branch contains its bases, so one checkout gets a whole stack: `gpu-sdpa` has every GPU branch (and an
11 November `cpu-resident` with its bases), `cpu-grouped-syrk` the multimodular CPU solver alone.

**The chain.** The published CPU chain through [#359](https://github.com/davidsd/sdpb/pull/359) can be checked out at `sdp-points`:

    git clone -b sdp-points https://github.com/davidsd/sdpb.git

The original `cpu-combined` merge also carries David Simmons-Duffin’s objective-threshold stops
([#306](https://github.com/davidsd/sdpb/pull/306)) and restart from an incomplete text checkpoint containing only x and y
([#307](https://github.com/davidsd/sdpb/pull/307)). Both are off by default. The solver and OPE-scan recipes use
ordinary termination and complete checkpoints. The two proposals have been recommended for withdrawal.

It contains every branch of the tables of CPU speed, new options, and `pmp2sdp` and `spectrum` above except
`initial-seed` (all merged on current `master` in `cpu-combined`, with the multimodular methods, sparse B and the step
length in double turned on by default from `cpu-recipe-behaviour`), and every branch of the chain from
`sdpb-buffered-json-reads` up: the fixed-width kernels, the node-shared block solve, flat storage, resident mode's
client, pmp2sdp's two-set start, assembled parts, streamed and sampled input, and `sdp_points`/`sdp_reencode`. It
contains none of the GPU branches. To combine branches from different
stacks, merge them yourself (`git fetch https://github.com/davidsd/sdpb.git <branch> && git merge FETCH_HEAD`).
Many of them add to the same lists (option registration, tests, build files), so expect conflicts there, and
run the tests on the result.

Build with CMake as [Install.md](../Install.md) describes, then run the tests
(`ctest --test-dir build --output-on-failure`).

**The GPU backend** needs NVIDIA GPUs with INT8 tensor cores (developed on H200s, CUDA 12):

    cmake -B build -DSDPB_ENABLE_GPU=ON -DCMAKE_CUDA_ARCHITECTURES=90-real <the usual options>

(`90` is the H100/H200 compute capability; use your GPU's), then run `sdpb --gpu`. Without the option the build
needs no CUDA. `src/gpu/README.md` has the details.

**Runs at low precision** (well below SDPB's usual 768 to 1024 bits) also need a recent build of the bootstrap
collaboration's Elemental fork, which SDPB builds against: before it, its `Axpy` with α = ±1 and its `MakeSymmetric` rounded
away the guard limb, so a symmetrized matrix differed from its transpose in the last limb, and a Cholesky decomposition could
fail (in tests, at 192 bits on a small problem and at 384 on sdpb-test-01). Merge request
[!11](https://gitlab.com/bootstrapcollaboration/elemental/-/merge_requests/11), which makes both exact, was merged into the
fork's `master` on 3 December 2026; build Elemental from that `master` for such runs.

## Adding a branch

Other groups' experimental branches are welcome: a pull request that adds one fills in its row of the table.

## Problems

Report problems as an [issue on davidsd/sdpb](https://github.com/davidsd/sdpb/issues) naming the branch, or on its
pull request, with what you ran (command, ranks and nodes, precision) and what you expected.
