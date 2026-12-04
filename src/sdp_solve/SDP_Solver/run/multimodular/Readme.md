# Multimodular per-block Cholesky and Trsm

SDPB's behaviour for polynomial matrix programs up to `--precision=3200` (it was the option `--multimodularTrsm`, now
retired: accepted, and changing nothing). The reference path, `El::Cholesky` and `El::Trsm`, runs with
`SDPB_TEST_HOOKS=el_trsm`.

## What it replaces

In `initialize_schur_off_diagonal()` (`step/initialize_schur_complement_solver/compute_Q.cxx`), each Schur block is
factored, S_j = L_j L_j^T (`El::Cholesky`), and then P_j = L_j^{-1} B_j is solved (`El::Trsm`, with B_j the block of
`free_var_matrix`, P_j x N). Both run in BigFloat. For a large SDP (nmax=10 stress-tensor bootstrap, 1024 bits, one
128-core node) they take more than half of each iteration: about 300 ns per 1024-bit multiply-add, for ~P^2 N/2 of
them.

## Idea

Do the O(n^3) work as matrix multiplications on integers, as `bigint_syrk` does for Q = P^T P (see
`../bigint_syrk/Readme.md`). Blocked Cholesky and Trsm consist almost entirely of updates C -= A op(B). Only small
diagonal blocks (at most 32 x 32) need divisions and square roots, and those stay in BigFloat.

`multimodular_gemm_sub(C, A, op(B))` (`multimodular_gemm.cxx`; it and `blocked_cholesky_trsm.cxx` are compiled into
`sdpb_util`, in `src/sdpb_util/`, so that pmp2sdp's two-set encoding can use the product too: `sdp_solve` depends on `pmp2sdp_lib`):

1. **Fixed point.** Row i of A and column j of op(B) are multiplied by 2^(bits - e), where e is the exponent of
   their largest entry and bits = precision + 64 guard bits. The results are truncated to integers a_il, b_lj
   (|a|, |b| < 2^bits). The update error is then ~k 2^-bits max_l|A_il| max_l|B_lj|. For the Cholesky this is
   the usual normwise backward error |dA_ij| ≲ ε sqrt(A_ii A_jj).
   The scale factors are powers of 2, so the scaling itself is exact. `Matrix_Normalizer` (used by `bigint_syrk`)
   is not used here: it normalizes columns only, by their 2-norms, at exactly `precision` bits. An entry 2^-k below
   its row's norm then keeps only precision - k bits, which costs accuracy in a triangular solve.
2. **Residues** modulo primes p < 2^21 from `Fmpz_Comb`, computed directly from the mpf limbs with BLAS
   (`sdpb_util/bigint_shared_memory/fmpz/blas_residues.hxx`): each integer is split into 24-bit chunks, and the residues of a batch
   are one dgemm with the table 2^(24t) mod p. They are stored as int32 and converted to double per prime.
3. **One `cblas_dgemm` per prime.**
4. **CRT, also by BLAS** (`blas_residues.hxx`): one dgemm of the residues with the 24-bit chunks of M/p, then the
   chunks are added up with carries. Chunks below 2^(24 t0) are not formed. The integer error this leaves is
   below num_primes 2^21 2^(24 t0), ~2^89 below the fixed-point truncation of step 1; after the conversion to a
   BigFloat of precision P, |v - c| < 2 num_primes 2^21 2^(24 t0) + 2^-P |c| (the contract, in
   `blas_residues.hxx`). The result is therefore **not** always bitwise equal to that of FLINT's exact
   `fmpz_multi_CRT_ui` (`Multimodular_Blas_Config::flint_crt`, used by the unit tests). t0 is a multiple of 8
   (whole limbs), so both conversions truncate at the same bit and agree for almost all entries; they differ
   where c lies within the CRT error of a truncation boundary. Exact dyadic inputs do this: c = 2^K has a long
   run of zero bits, the error borrows across the kept limbs, and 1 - 1*1 gives 2^-830 at 768 bits (2^-1086 at
   1024 bits) instead of 0. Such differences are below the working precision of the terms.
   On the same data and in the same loop, the restore step (CRT, conversion to BigFloat, update of C) takes 2.3 s
   instead of 6.1 s with FLINT's CRT (975 x 975 Cholesky + Trsm with 1834 columns, 1024 bits, one core).
5. C_ij -= c_ij 2^(e_i + e_j − 2 bits).

`multimodular_cholesky_lower` (`blocked_cholesky_trsm.cxx`): recursive halving; A11 → chol, L21 = A21 L11^{-T},
A22 −= L21 L21^T (lower part only).

`multimodular_trsm_left_lower`: two variants.
- Recursive halving: X1 = L11^{-1} B1; B2 −= L21 X1; X2 = L22^{-1} B2.
- Left-looking over panels of 32 rows: B_p −= L_{p,<p} X_{<p}, then X_p = L_pp^{-1} B_p. Each entry of L and
  X, and each output, is converted once. X's residues are stored at a fixed scale per column with 32 bits of
  headroom; if a later panel exceeds it, that column's residues are recomputed.
- Left-looking is used when B has at most 2x as many columns as L has rows.

**B's zero structure**. Column j of P = L^{-1} B is zero above B's first nonzero row f_j, since L is lower
triangular, and zero if B's column is. In SDPB, B's zero columns and rows come from the crossing equations: in a 3d
Ising stress-tensor SDP at derivative order 18, a block's B is nonzero on 3–5 runs of columns, and the 1065-row blocks' columns start at rows 0, 710, 852,
923 or 994. So:
- `multimodular_gemm_sub` leaves op(B)'s zero columns out of the residues and the dgemm (the recursive Trsm and the
  Cholesky's updates go through it);
- the left-looking Trsm solves B's nonzero columns in order of f_j, and a chunk's columns whose f_j lie in one panel form a
  group whose products B_p -= L_{p,<p} X_{<p} start their inner dimension at the group's smallest f_j.
The terms left out are products with exact zeros. Row scales are still those of whole rows of L and the primes those of
the full inner dimension, so every remaining integer and residue is that of the dense product, and the result is the same
bit for bit (unit test "multimodular Trsm and GEMM: B's zero structure"). On that SDP this leaves 0.577
of the products' multiply-adds (0.833 for zero columns alone).

## In SDPB (`Multimodular_Block_Factor`)

A block lives on a grid of g ranks.
- If the grid is on one node, the lower triangle of its factor is held once per node, in an MPI-3 shared-memory
  window (`Shared_Window_Array`). Each rank has its own El::Matrix of mpf structs whose limbs point into the window;
  sizes and exponents are published to the window after each write phase (`Fence()`).
  The ranks write their own entries of S into the window. The Cholesky splits, at each recursion level of at least
  256 rows, the L21 solve and the A22 update by columns over the grid; each rank writes its columns in place, and
  smaller parts are computed by grid rank 0. The Trsm copies B into a second shared window and splits its columns
  over the grid; each rank solves its columns in place with the shared L.
- If the grid spans several nodes, every rank holds its own copy of the lower triangle instead, filled by panel
  allgathers, and B's columns are split over the grid with a [STAR,VR] copy.
- On one rank, B is solved in place.
- The factor's strictly upper triangle keeps the input values, as `El::Cholesky` leaves it.

Results do not depend on which of these layouts is used (unit test `Multimodular_Block_Factor`).

## Cholesky of Q on one node: the panel through node memory

`multimodular_cholesky_upper_dist` (`--multimodularCholeskyQ`, `multimodular_cholesky_dist.cxx`) is El's
`UpperVariant3Blocked`: for each panel of 64 rows, A11 is factored, A12 := A11^{-T} A12 on [STAR,VR], and the trailing
update A22 -= A12^T A12 runs on each rank's [MC,MR] part. El brings A12 to every rank twice, as [STAR,MC] and as
[STAR,MR] (all-gathers of serialized BigFloats), and every rank then makes the fixed-point residues of its rows and
columns of A12; on the 31 x 4 grid of one 124-rank node the 31 ranks of a grid column make the same ones.

When every rank of Q's grid is on one node (Environment's nodes, so also the test hook `fake_nodes`), `Node_Panel_Share`
replaces both: each rank writes, for its [STAR,VR] columns of A12, the column's exponent and length, its left and right
residues (`multimodular_fixed_columns`) and its serialized entries into a node-shared window; after one node barrier each
rank reads the residues of its rows and columns and runs the product and CRT (`multimodular_gemm_sub_fixed`), and reads its
own entries of A12. A column's residues depend only on its entries and exponent, so every integer, prime product and CRT is
the one `multimodular_gemm_sub` computes, and the factor is the same bit for bit (unit test
"multimodular_cholesky_upper_dist: node modes give the same bits": one node against two and three fake nodes, which keep
El's all-gathers). On several nodes El's path is unchanged.

Measured at the n14 walk call (n = 3,406, 256 bits, 1 x 124): the [STAR,MR] all-gather was 0.69 of a 1.9 s Cholesky_Q
(2.53 of ~6.2 s at n18, n = 5,458, 384 bits). The window holds two buffers of 64 x n residues (both kinds, all primes) and
entries, ~135 MB at n14 and ~290 MB at n18.

## Settings

The defaults are in `Multimodular_Blas_Config` (`multimodular_blas.hxx`); there are no run-time options. For tests, the test hooks
`SDPB_TEST_HOOKS=multimodular_base_size=N,multimodular_distributed_min=N` (until this change the environment variables
`SDPB_MULTIMODULAR_BASE_SIZE` and `SDPB_MULTIMODULAR_DISTRIBUTED_MIN`, now refused) override `base_size` and
`distributed_min_size` in sdpb's
multimodular Trsm and in Q's multimodular Cholesky, so that small SDPs go through the multimodular kernels.

Limits: above `--precision=3200` (the residues and CRT in double are exact only up to about 322 primes;
`multimodular_precision_supported()`), and with SDPA input (`.dat`, `.dat-s`), whose solver does not use them, sdpb runs
`El::Cholesky` and `El::Trsm` for the Schur blocks and Q instead (`Solver_Parameters::apply_behaviour()`).

| setting | default | meaning |
|---|---|---|
| `base_size` | 32 | diagonal block size in BigFloat; panel height of the left-looking Trsm |
| `guard_bits` | 64 | guard bits of the fixed point (see 1.) |
| `column_chunk` | 256 | columns of op(B) per batch in the GEMM (memory for residues) |
| `left_looking` | true | left-looking Trsm for few columns; recursive otherwise |
| `left_looking_max_ratio` | 2 | left-looking if columns ≤ ratio · rows |
| `growth_bits` | 32 | left-looking Trsm: headroom of the per-column scale of X |
| `left_looking_bytes` | 384 MiB | left-looking Trsm: memory for the stored residues of X |
| `gemm_A_bytes` | 0 (off) | bound on the memory for A's residues (row blocks) |
| `flint_crt` | false | exact FLINT CRT instead of the BLAS CRT (tests) |
| `distributed_min_size` | 256 | Cholesky levels of at least this size are split over the grid |

## Tests

`test/src/unit_tests/cases/multimodular_blas.test.cxx`:
- BLAS residues equal FLINT's (`bigint_to_residues()` in `residues.hxx`); the BLAS CRT is exact for t0 = 0 and within its
  error bound otherwise, against FLINT's exact CRT; at the working precision (768 and 1024 bits), exact dyadic and
  boundary integers (±2^K, ±2^K ± 1, 0, ±1, 3) are within the bound after conversion
  (`blas_residues.test.cxx`);
- GEMM, Cholesky and both Trsm variants against El at the working precision (backward errors); BLAS CRT vs FLINT
  CRT within the bound, and bitwise equal in at least 99% of the entries (this catches a misaligned t0);
- GEMM with exact dyadic inputs (1 - 1*1, 2^(a+b) - 2^a 2^b, dyadic matrices with exact cancellation): within
  2^(2 - precision) of the term scale of the exact answer, with both CRTs;
- `Multimodular_Block_Factor` on distributed blocks (one rank, all ranks; shared window and per-rank copies)
  against `El::Cholesky` + `El::Trsm`.

`test/src/integration_tests/cases/end-to-end.test.cxx`: the 1d and nmax6 problems with the multimodular kernels (the
behaviour) and with `El`'s (the sections "El's kernels"), against the same reference outputs. Their Schur complement blocks are below `base_size`, so these sections check
the plumbing only; the section "primal_dual_optimal, multimodular small base" sets `base_size` 4 (and
`distributed_min_size` 8) through the environment, so that the GEMM, Trsm and CRT run in a solve. Its blocks are each on
a one-rank group, so the distributed Cholesky runs only in the unit test.

## Measurements

nmax=10 stress-tensor development SDP, 1024 bits:
- Kernel, block 975 x 1834, one core: Cholesky + Trsm 35 s vs El's 362 s. Backward errors at El's level (2^-1021)
  against a 2048-bit MPFR reference, also at late iterations with κ(S) ~ 2^330.
- One node, 128 ranks (`srun`, `--maxSharedMemory=16G`), same node: 54.0 s/iteration vs El's 107.5 s, iterations
  equal to El's in every printed column (not bitwise: final objectives differ from El's by ~1e-241 relative). The
  node's sampled peak memory is ~19% above El's, for a short transient; steady memory is El's.
