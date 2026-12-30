# Matrices of the solver

This folder holds what `sdpb` needs of matrices of multiprecision numbers: products, Cholesky decompositions, triangular
solves, and the matrix Q. In earlier versions of SDPB, Elemental did this, except that the products for Q were computed
with FLINT and BLAS. Many processes shared a node, and several of them could share a block. Now a node runs one or two
processes. Each block belongs to one process, and the threads of the process share its blocks.

The solver itself (`sdpb/sdp_solve`, `sdpb/sdpa_solve`) has kept its order of steps and most of its function names. It
calls functions with Elemental's names that are declared in [Matrix.hxx](Matrix.hxx), e.g. `Gemm()` or
`ShiftDiagonal()`. Only `spectrum` and the test programs still use Elemental.

## Where things are now

`X = L L^T` and so on: L is a Cholesky factor. "Words" are the 64-bit words of a number, see below.

| Before | Now |
|---|---|
| `El::BigFloat` | [`BigFloat`](../sdpb_util/BigFloat.hxx), for single numbers. A matrix stores its entries in another form, `Fixed_Float`: a sign, an exponent and a fixed number of words in one piece, without a pointer. |
| `El::Matrix<El::BigFloat>` | [`Matrix`](Matrix.hxx), with `Get()`, `Set()`, and `View()` and `LockedView()` for parts of it |
| `El::DistMatrix<El::BigFloat>` for a block | `Matrix`. One process has the whole block, and its threads work on it together. |
| a block of `free_var_matrix` (B) and of `schur_off_diagonal` (P = L^{-1} B) | [`Staircase_Matrix`](Staircase_Matrix.hxx), which stores only the nonzero columns, and each column from its first nonzero row on. Its constructor puts the rows of B with many zeros first. The Schur complement is reordered in the same way before its Cholesky decomposition, so P has its rows in the new order. `dx` keeps the old one. |
| `Block_Diagonal_Matrix` with the Cholesky factors of X and Y | [`Cholesky_Factor`](Cholesky_Factor.hxx) for each block: L together with L^{-1} |
| `schur_complement_cholesky` | [`Schur_Cholesky_Factor`](Schur_Cholesky_Factor.hxx) for each block |
| `El::Trsm()` with a block's factor | `factor.lower_triangular_solve(matrix)`. For `schur_off_diagonal`, `factor.lower_triangular_solve(B_block)` returns the block of P |
| `lower_triangular_transpose_solve()` | `factor.lower_triangular_transpose_solve(vector)` |
| `cholesky_solve()` | the same name, for each block `factor.cholesky_solve(matrix)` |
| `lower_triangular_inverse_congruence()` and `min_eigenvalue()` for the step length | `factor.step_limiting_eigenvalue(M, dM, gamma)` ([step_limiting_eigenvalue.hxx](kernels/step_limiting_eigenvalue.hxx)). It is only as accurate as the step length needs, and there is none if the step is full. |
| `El::Gemm()` and `El::Syrk()` for blocks | `Gemm()` and `Syrk()` in [Matrix.hxx](Matrix.hxx), computed with residues as described below |
| `DistMatrix Q`, `BigInt_Shared_Memory_Syrk_Context`, `syrk_Q()`, `Cholesky(UPPER, Q)` and `El::cholesky::SolveAfter()` | [`Q_Cholesky`](Q_Cholesky.hxx): `syrk(P)`, then `cholesky()`, then `dy = solve(dy)`. `compute_Q()` calls `syrk()`. |
| `cholesky_condition_number(Q)` | `Q_Cholesky::condition_number()` |
| `Matrix_Normalizer` and `restore_syrk_output()` | `scale_columns()` in [Q_System.cxx](kernels/q/Q_System.cxx). P itself is not changed, and `solve()` accounts for the scales of Q. |
| `Fmpz_Comb` and the functions that compute and restore residues | [`Residue_Basis`](kernels/Residue_Basis.hxx) |
| shared memory windows for residues | ordinary memory of the process |
| `Blas_Job_Schedule` and LPT scheduling | tasks that free threads take, see below |
| `restore_and_reduce()` | [`Message_Pump`](kernels/q/Message_Pump.hxx): sends the contributions to Q while other threads compute |
| `initialize_P()` and `syrk_Q()` in `compute_S.cxx` of the SDPA solver | `Cholesky_Factor::add_traces_and_estimate_lost_bits()`, which needs no P, then `Q_Cholesky::set_upper_by_columns()`. For `Q_Cholesky::syrk_by_columns()` see [below](#s-of-the-sdpa-solver) |

And the folders:

| Before | Now |
|---|---|
| `sdp_solve/SDP_Solver/run/bigint_syrk/` | [kernels/q/](kernels/q) |
| `sdpb_util/bigint_shared_memory/` | [kernels/](kernels) for the solver. The files that `pmp2sdp` still needs are in `pmp2sdp/multimodular/` |
| `sdpa_solve/SDP_Solver/run/step/bigint_trmm/` | not needed: `Gemm()` does these products |
| `sdp_solve/Block_Info/block_timings.hxx` | [block_costs.hxx](../sdp_solve/Block_Info/block_costs.hxx) |
| functions and constants for MPI in `El::mpi` | the same names in `Sdpb::mpi` ([mpi.hxx](../sdpb_util/mpi.hxx)) |

### What is new in the solver

Most files of `sdpb/sdp_solve` have kept their names. The new ones, in `sdp_solve/` unless another folder is given:

| What | Where |
|---|---|
| Is a point feasible or optimal, with rounding errors taken into account? | [optimality.hxx](../sdp_solve/SDP_Solver/run/optimality.hxx) in `SDP_Solver/run/`. `compute_feasible_and_termination()` still takes the decision |
| The residues computed again, more accurately, before the solver reports such a point | `compute_residues_by_terms.cxx` next to it |
| The errors removed from the point where the solve is about to end, at a "jump" or otherwise | [step/remove_errors_where_solve_ends.hxx](../sdp_solve/SDP_Solver/run/step/remove_errors_where_solve_ends.hxx) next to it |
| A change of the search direction that makes the step longer, and when it is tried | [centrality_correction.hxx](centrality_correction.hxx) for one block, [step/centrality_correction.hxx](../sdp_solve/SDP_Solver/run/step/centrality_correction.hxx) in `SDP_Solver/run/` for all |
| A Cholesky decomposition that fails, or another sign that the precision is too low | [Higher_Precision_Needed.hxx](../sdpb_util/Higher_Precision_Needed.hxx) in `sdpb_util/`, caught by `SDP_Solver::run()` |
| Which problem a saved state belongs to | [Problem_Record.hxx](../sdpb_util/Problem_Record.hxx) in `sdpb_util/` |
| An SDP in a working basis, and the way back to the original one | [SDP/SDP_Working_Basis.hxx](../sdp_solve/SDP/SDP_Working_Basis.hxx), [to_original_basis.hxx](../sdp_solve/to_original_basis.hxx) |
| The rows of a matrix of constants replaced by linear combinations of them | [SDP/combine_rows.hxx](../sdp_solve/SDP/combine_rows.hxx), called by [Loaded_SDP](../solve/Loaded_SDP.hxx) |

## How it is organized

- **This folder** has the classes that the solver uses. They have no template parameter: all matrices of a solve have
  the same number of words, and `with_words()` ([with_words.hxx](with_words.hxx)) picks the code for it once in each
  operation.
- **[kernels/](kernels)** has the algorithms, as templates over the number of words, e.g. `Fixed_Float<L>`. There `L` is
  always a number of words, never a Cholesky factor. The top of [Fixed_Float.hxx](kernels/Fixed_Float.hxx) defines the other terms used
  there: digit, residue, tile, strip.
- **[kernels/q/](kernels/q)** has the matrix Q, which is spread over all processes.

### Precision and the number of words

For a precision of `n` bits, SDPB uses `n / 64` words, rounded up, plus one. GMP does the same, since the first word of
its numbers can be almost empty. For example, `--precision=1100` needs 18 + 1 = 19 words.

The compiler makes separate code for each number of words. By default, a build has the numbers from 4 to 17, for up to
1024 bits, and 20, 24 and 28. If the build lacks the number that a precision needs, SDPB takes the next larger one that
it has: 20 for 1100 bits. To have 19 as well, which is somewhat faster at that precision:

    cmake -DSDPB_WORDS="4;5;6;7;8;9;10;11;12;13;14;15;16;17;19;20;24;28" ...
    ./waf configure --words="4 5 6 7 8 9 10 11 12 13 14 15 16 17 19 20 24 28" ...

Fewer numbers make the build faster. If there is none for a precision, SDPB stops with a message that names the number
to add.

The largest possible number is 28, for 1728 bits. This is a limit of the solver, which earlier versions of SDPB didn't
have. Its products are computed modulo up to 250 primes ([Residue_Basis.hxx](kernels/Residue_Basis.hxx)). Longer numbers
need more primes, and then some sums would no longer be exact. The extra words that Cholesky decompositions use (see
below) are taken into account.

## Products of matrices

Earlier, only Q was computed with integers modulo many small primes, see `bigint_syrk` in the earlier versions. Now all
large products C = A B are:

1. Each row of A and each column of B is divided by a power of 2 so that its largest entry is about 1, or for
   Q so that the norm of the column is at most 1. Then both are multiplied by a common large power of 2, and the entries
   are cut to integers. For reduced-precision products forming P and Q, the exponent of this power of 2 is the
   requested bit count. The top base-2^24 digit can be partial. Both the prime count and the cutoff for low
   digits in reconstruction use the actual bit count.
2. Each integer is replaced by its residues modulo a set of primes just above 2^23. Residues are between -2^22 and 2^22,
   about, so a sum of up to 511 products of two residues is exact in double precision. Longer sums are reduced in
   between.
3. For each prime, a matrix product in double precision gives the residues of C.
4. The Chinese remainder theorem gives the entries of C from their residues, and the powers of 2 are undone.

Steps 2 and 4 are matrix products in double precision too: a residue is a linear combination of an integer's digits in
base 2^24. So nearly all the work is done by one function, `gemm` for doubles ([gemm.hxx](kernels/gemm.hxx)). We don't
call a BLAS library, because the ones we know make threads wait for each other when many call them with small matrices.

If a matrix is a factor of several products, its residues can be kept: `Matrix::keep_residues(vectors)` computes
them once, for the rows or for the columns: `Residues_Of::rows` is what a product needs of its left factor A, and of a
right factor that is transposed, as in B A^T. The solver keeps both for the bilinear bases, and the columns for Y.

## Cholesky decomposition of a block

`Cholesky_Factor` and `Schur_Cholesky_Factor` compute L together with its inverse, by a recursion that splits the matrix
in half ([factor_and_invert.hxx](kernels/factor_and_invert.hxx)). Then a triangular solve with many columns is a product
with L^{-1}. In reduced precision a large Schur block keeps only the inverses of its diagonal pieces (at most 288
rows). [Forward substitution](kernels/triangular_solve.hxx) alternates products with these inverses and updates
by the off-diagonal blocks of L. For a single vector we substitute.

A product with an inverse can lose more digits than substitution, about as many as the condition number of L has. We
therefore compute L and L^{-1} with extra words, and round L at the end:

- For a block of X, one extra word.
- For a block of the Schur complement, as many as the condition number of L needs for the accuracy that is asked for (see
  the next section). With reduced precision the products in the recursion use only the required number of 24-bit
  digits, even when the matrix needs fewer than the minimum three storage words. We start each block at the precision
  the last iteration needed, unless the accuracy mode changed. Write S' and L' for the input and factor after scaling
  the diagonal. With all digits, check the residual of multiplying by the stored inverse,
  `v - L' (L'^{-1} v)`. With reduced precision, check the factor against the input instead. Compute
  `v - L'^{-1} S' L'^{-T} v` by triangular substitution and compare its norm to that of v times
  `2^{-S_bits}`. A mismatched factor and input can pass the inverse test. Both checks use a reproducible
  probe v with entries uniform on [−1, 1), so an error in a direction almost orthogonal to v can go unnoticed.
  An error along just one direction in a block of n rows typically appears smaller by a factor of sqrt(n).
  With pieces, the largest entry of `L'^{-T} v` or of a diagonal inverse, whichever is larger, sets the
  extra bits for propagation of errors between pieces. If either check fails, we restore
  all product digits, then increase the storage width if needed. Debug output counts the blocks factored again. If half as many words again as the solve has
  are not enough, we solve by substitution. So we do for blocks of at most ten rows.

If a pivot isn't positive, these classes throw `Not_Positive_Definite`. The solver adds which matrix and which block it
was, and stops or asks for a higher precision.

## How accurate a search direction is

This is what `--searchDirectionPrecision=reduced` does, the default. With `full`, all matrices below have all bits of
`--precision`.

`X`, `Y`, `x`, `y` and the residues of the equations have all bits of `--precision`. The search direction doesn't need
them: a direction that is right to a few bits makes nearly the same step. So everything that is only used to compute it
has as few bits as it can. This is where nearly all the time goes. The matrices are a block S of the Schur complement,
its Cholesky factor L, P = L^{-1} B and Q = P^T P.

- **S and L.** An error of L used consistently acts as a relative error of S. The inverse used to form P is
  approximate, while the substitutions for vectors use L itself. The difference acts on `P dy`. If `L^{-1} r` and
  `P dy` cancel in `L^T dx = L^{-1} r + P dy`, the error must still be small compared to the square root of Tr(X Y).
  A large `L^T dx` can in turn cancel against the primal residue in dX. Allow 32 bits plus as many bits as the
  larger of the two norms exceeds this square root. Both come from sums of squares before the last triangular
  substitution for dx and dy respectively. SDPA mode has only the norm of `L^T dx`.
- **P and Q.** Their products need these bits plus the loss from factoring Q. A small eigenvalue can be much smaller
  than every pivot. For Q scaled by the column norms to within powers of two, write `Q = R^T R`. The squared norm
  of the solution of `R^T z = v` is `v^T Q^{-1} v`. For a vector v with entries drawn uniformly from [-1, 1],
  its mean is one third of the trace of the inverse. `Q_Cholesky::lost_bits()` takes the exponent of the largest
  squared norm from three such vectors. This is an estimate. The draws are reproducible from the number of
  factorizations in the solve. Each new solve starts the sequence again.
- **Checking a direction.** The first step uses all bits, unless `ope_oracle` goes on from the
  request before. Later steps choose their number from the losses of the step
  before (`Direction_Accuracy.hxx`). These are estimates. The main solver
  decides nothing from them. Whether the bits were enough is
  measured before each step, from what the direction leaves of its equations (`Direction_Error.hxx`). With fewer than 24
  right bits the step is computed again with all bits. This measures the error in the norm of S, so an error of S itself
  can hide. The main solver therefore checks each factor of S directly. SDPA mode has no such check, and compares the bits
  of S with what its traces and its factorization lost, before it computes a direction.

What the error of a direction leaves in the residues is proportional to the size of the step. The next steps remove it and
leave a smaller one, so the residues fall together with the steps, but they stay above the thresholds. The solver needs
small residues for two things:

- **To choose a step,** it has to know if the point is feasible. Without rounding, a step of length t would leave 1 - t of
  the errors before it. The solver takes a step as from a feasible point if this is below the thresholds, by its usual
  test, whatever the errors of the directions have added.
- **To end.** If the solve would end at the next point without its errors, the point is refined until they are only
  rounding errors of all bits (`remove_errors_where_solve_ends()`). This is so in a jump, if Tr(X Y) is below the
  threshold of the gap, or if a feasible point is all that was asked for. (Tr(X Y) is the gap that a feasible point
  has.)

Refinement solves the equations for the residue that is left, with the same factors. A small change can still be large next
to the smallest eigenvalue of `X` or `Y`, so it counts only if the refined `X` and `Y` stay well inside the positive
matrices. `X` is computed again from the refined `x`. The solver goes on with exactly the point whose residues were
checked: to add up the same step in another order can round differently. If the refinement doesn't work, the point stays as it
is.

A reduced step is computed again with all bits if fewer than 24 bits of the direction are right,
if the errors of a jump cannot be removed, or if Q (S in SDPA mode) is not positive definite at the
chosen precision. In SDPA mode the estimated loss in the traces or in the factorization of S can also
require a repeat. `step()` reports the failure to `step_with_enough_bits()`. With all bits, a failed
factorization or jump ends the solve and requests higher precision. A direction below 24 bits alone
does not end the solve. The log counts these directions on retries and suggests increasing
`--precision`. A step starts with all bits if the gap is closed at a point treated as feasible.

The tests that end a solve are the same as with all bits, and they look at the point that the solver has, with all bits,
whatever the direction was that led there.

## The matrix Q

Q = sum_j P_j^T P_j has a contribution from each block j, and each process has some of the blocks. After Q comes its
Cholesky decomposition Q = R^T R. In the timers these two steps are `syrk` and `Cholesky_Q`.

### Scaling

`Q_Cholesky::syrk()` first computes the norms of the columns of P, over all blocks of all processes, and divides each
column by a power of 2 so that its norm is at most 1. (`Matrix_Normalizer` divided by the norm itself. A power of 2
causes no rounding.)

By the Cauchy-Schwarz inequality, all entries of Q are then at most 1. The same is true for every partial sum of Q, for
the entries of R, and for Q minus the part of R^T R that has been subtracted so far. So a single set of primes, with
room for numbers of size 1, is enough for the sum over all blocks and also for the Cholesky decomposition.

### Q is never written out

As in the earlier versions, the residues of P give the residues of Q, prime by prime. Earlier, Q was then restored from
its residues to `BigFloat`s, and `Cholesky()` took it from there. The Cholesky decomposition consists mostly of
subtracting products from Q, which would turn it into residues again. So Q stays in residues, and an entry is restored
only when its row is factored.

`syrk()` leaves these residues in the `Q_Cholesky`, and `cholesky()` uses them up. There is no function that returns Q.

### Tiles and processes

Q is cut into tiles of 64 x 64 entries, of which only the upper triangle is kept
([Tile_Layout.hxx](kernels/q/Tile_Layout.hxx)). Groups of 3 x 3 tiles are dealt out to the processes in a
two-dimensional cyclic pattern, as Elemental does with single entries.

- **Forming Q** ([Gram_Matrix.hxx](kernels/q/Gram_Matrix.hxx)). A task is the product of two ranges of columns of P,
  modulo one prime. If P has zeros at the top of these columns, they are left out. The sum of a task is cut into tiles
  and sent to the processes that own them, which add up what they receive.
- **Cholesky decomposition** ([Tile_Cholesky.hxx](kernels/q/Tile_Cholesky.hxx)). A task is to factor a diagonal tile, to
  solve for another tile in its row, or to subtract the product of two tiles of finished rows from a tile below.

There is no fixed schedule. A thread that is free takes the next task, the most urgent one first in the Cholesky
decomposition ([Tile_Queue.hxx](kernels/q/Tile_Queue.hxx)). If there are several processes, one thread of each does
nothing but send and receive messages ([Message_Pump.hxx](kernels/q/Message_Pump.hxx)). This is why each process then
needs at least two threads.

For the same P, R does not depend on how the blocks are distributed, nor on the number of processes or threads: sums of
integers don't depend on their order.

### S of the SDPA solver

The solver for the SDPA format factors its Schur complement S with `Q_Cholesky` too. An entry of S is the trace of a
constraint F_p with a matrix U_q made from another one, F_q. Only the nonzeros of F_p are needed.
`Cholesky_Factor::add_traces_and_estimate_lost_bits()` computes U_q and the traces with residues for 32 constraints F_q at a time
([sparse_traces.cxx](kernels/sparse_traces.cxx)). It adds the results for each block to S as multiple-precision numbers,
in ranges chosen from the memory limit (see [Usage](../../../docs/Usage.md#solving-sdpa-problems)).
`Q_Cholesky::set_upper_by_columns()` sums each range over processes and keeps the local tiles in residues.
The diagonal scales of earlier columns suffice together with the new ones, because only the upper triangle is read.
Within a range, the sparser member of a pair supplies F_p. Between ranges the earlier one supplies F_p, so each U_q
is formed only once. Several processes can share the traces of a large block.
`distribute_and_share_blocks()` ([distribute_blocks.hxx](../sdpb_util/block_mapping/distribute_blocks.hxx)) decides
which.

The code has a second way. S also has the form P^T P, with one column of P for each constraint, and
`Q_Cholesky::syrk_by_columns()` asks for a range of columns at a time, because all of P would need too much memory.
`prefer_nonzeros_of_F()` in [compute_S.cxx](../sdpa_solve/SDP_Solver/run/step/compute_S.cxx) compares the times of the
two. With the times measured now, the traces win for every problem whose constraints have a nonzero, also if they have
no zeros at all: a trace needs only one triangle of F_p. So today only the unit tests form S from P.

## Threads and memory

- All threads belong to one pool (oneTBB). `parallel_for()` ([parallel_for.hxx](parallel_for.hxx)) runs over the blocks,
  and the products inside a block use the same threads, so a large block at the end doesn't leave the others idle.
- The memory of a matrix comes from [`Memory_Pool`](kernels/Memory_Pool.hxx), which keeps it for the next matrix of
  about the same size. It lies in a few large areas, so that a network library that pins messages can't split it into
  more mappings than Linux allows. `--maxMemory` limits what the pool keeps ([resources.hxx](resources.hxx)).
  Unlike in earlier versions, the solver may exceed it if it needs more.
- The pages of the memory are dealt out evenly to the sockets that the process runs on ([numa.hxx](kernels/numa.hxx)).
- `--procGranularity` and `--maxSharedMemory` are still accepted, with a warning that they have no effect: there are
  no shared memory windows.
- There is no `block_timings` file: the blocks are assigned to processes by a cost computed from their sizes
  ([block_costs.hxx](../sdp_solve/Block_Info/block_costs.hxx)). So every run on the same number of processes has the same
  distribution.
