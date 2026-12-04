#pragma once

// More block-local stages of the distributed solver
// on the fixed-width floats of sdpb_util/fixed_width/fp.hxx, with the tools of kernels
// (sdpb_util/fixed_width/distributed.hxx). Each is off by default and
// returns false when off (the caller then runs El's code unchanged); the
// limbs come from Fixed_Width_Bilinear::stage_limbs().
//
// fixed_width_products:
//   minus_product: out = C - A B (C absent: -A B), every block n x n on its
//   own grid: A and B gathered to every rank of the grid (B through the
//   cache of distributed.hxx, so Y is gathered once a row), each rank forms
//   its own local entries of out, each one accumulation from C, rounded
//   once. Used for -XY and the corrector's R = -XY - dX dY.
// fixed_width_constraint_sums:
//   schur_rhs: dx = -dual_residues - Tr(A_p Z), compute_schur_RHS's
//   formula: t = Z_sub q_k (each entry rounded once), then -(d_p + sum over
//   both parities of q_k . t) in one accumulation; the entries split over
//   the grid's ranks and all-gathered.
//   weighted_sum: result = sum_p A_p a_p, constraint_matrix_weighted_sum's
//   formula: each sub-block entry s sum_k (Q_ik a_k) Q_jk (s = 1 on the
//   diagonal sub-blocks, 1/2 off it; Q_ik a_k rounded once, as El's
//   DiagonalScale, then one accumulation), each rank its own local entries,
//   upper triangle mirrored (MakeSymmetric(UPPER)'s convention, here also on
//   1 x 1 block structures, where El's Gemm leaves it symmetric only to
//   rounding). With an addend C (the callers' "- X" and "+ primal_residues"),
//   C's local entry starts the same accumulation: one rounding in all.
// fixed_width_cholesky:
//   cholesky: the block gathered to every rank of its grid, a left-looking
//   Cholesky on each (L_ij = (A_ij - sum_k<j L_ik L_jk) / L_jj, the sum one
//   accumulation from A_ij, then one division or square root, at L + 2
//   limbs through mpf), each rank writing its local lower-triangle entries.

#include "sdp_solve/SDP_Solver.hxx"
#include "sdpb_util/Timers/Timers.hxx"

#include <El.hpp>

#include <string>
#include <vector>

namespace Fixed_Width_Stages
{
  // The kernels on plain block vectors with explicit limbs (unit tests):
  // num_points[bi], dims[bi] of each local block bi; bases[2 bi + parity]
  // (sdp.bilinear_bases); Z, result: 2 blocks per bi; dx, a: 1 per bi.
  void minus_product_blocks(
    const std::vector<El::DistMatrix<El::BigFloat>> &A,
    const std::vector<El::DistMatrix<El::BigFloat>> &B,
    const std::vector<El::DistMatrix<El::BigFloat>> *C,
    std::vector<El::DistMatrix<El::BigFloat>> &out, int limbs, bool cache_B);
  void schur_rhs_blocks(
    const std::vector<size_t> &num_points, const std::vector<size_t> &dims,
    const std::vector<El::DistMatrix<El::BigFloat>> &bases,
    const std::vector<El::DistMatrix<El::BigFloat>> &dual_residues,
    const std::vector<El::DistMatrix<El::BigFloat>> &Z,
    std::vector<El::DistMatrix<El::BigFloat>> &dx, int limbs);
  void weighted_sum_blocks(
    const std::vector<size_t> &num_points, const std::vector<size_t> &dims,
    const std::vector<El::DistMatrix<El::BigFloat>> &bases,
    const std::vector<El::DistMatrix<El::BigFloat>> &a,
    const std::vector<El::DistMatrix<El::BigFloat>> *C, int sign,
    std::vector<El::DistMatrix<El::BigFloat>> &result, int limbs);

  // A <- its Cholesky factor in the lower triangle (upper triangle left as
  // it is, as El::Cholesky(LOWER) does); throws on a non-positive pivot
  void cholesky_block(El::DistMatrix<El::BigFloat> &A, int limbs);

  // A <- L^-1 A L^-T, the step length's congruence (A symmetric, L
  // the lower triangle of a Cholesky factor; El: two Trsm). L and A gathered
  // to every rank of the grid; M = L^-1 A by forward substitution, column by
  // column, each entry one accumulation from A's (rounded once) divided by
  // L_ii; then each of the rank's local columns j of L^-1 M^T the same way
  // from row j of M; each rank writes its own local entries.
  void congruence_block(const El::DistMatrix<El::BigFloat> &L,
                        El::DistMatrix<El::BigFloat> &A, int limbs);

  // The solver's hooks: false when the option is off (stage_limbs()).
  bool minus_product(const std::vector<El::DistMatrix<El::BigFloat>> &A,
                     const std::vector<El::DistMatrix<El::BigFloat>> &B,
                     const std::vector<El::DistMatrix<El::BigFloat>> *C,
                     std::vector<El::DistMatrix<El::BigFloat>> &out,
                     Timers *timers);

  bool schur_rhs(const Block_Info &block_info, const SDP &sdp,
                 const Block_Vector &dual_residues,
                 const Paired_Block_Diagonal_Matrix &Z, Block_Vector &dx,
                 Timers *timers);

  // result = sum_p A_p a_p + sign C (C may be null: no addend)
  bool weighted_sum(const Block_Info &block_info, const SDP &sdp,
                    const Block_Vector &a,
                    const Paired_Block_Diagonal_Matrix *C, int sign,
                    Paired_Block_Diagonal_Matrix &result, Timers *timers);

  // fixed_width_cholesky: cholesky_block at stage_limbs().cholesky, with
  // fallback: on a non-positive pivot (on any rank of A's grid; the
  // pivot is all-reduced over the grid, so every rank takes the same branch)
  // A is left as it was, and the block's Cholesky runs again with El's GMP
  // code at the working precision, with a warning on stderr (name,
  // block_index, parity: which block). A matrix that El cannot factor either
  // throws as without the option.
  bool cholesky(El::DistMatrix<El::BigFloat> &A, const std::string &name = "",
                size_t block_index = 0, size_t parity = 0);
  // congruence_block at the BigFloats' precision's limbs on every
  // block; false when the fixed-width Cholesky is off or that precision is
  // above the kernels' 16 limbs
  bool congruence(const std::vector<El::DistMatrix<El::BigFloat>> &L,
                  std::vector<El::DistMatrix<El::BigFloat>> &A);
  // the first non-positive pivot (A unchanged on every rank of its grid) or
  // -1 (A factored)
  int64_t cholesky_pivot(El::DistMatrix<El::BigFloat> &A, int limbs);
  // Whether cholesky() falls back (default on); the fallbacks this
  // process took; test hook: this rank of each grid sees a failed pivot
  // (-1: none)
  bool &cholesky_fallback();
  size_t &cholesky_fallbacks();
  int &cholesky_test_fail_rank();
}
