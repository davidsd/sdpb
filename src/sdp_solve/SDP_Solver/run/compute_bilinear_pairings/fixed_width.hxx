#pragma once

// The bilinear pairings (compute_A_X_inv,
// compute_A_Y) on the fixed-width floats of sdpb_util/fixed_width/fp.hxx
// instead of El::BigFloat. In sdpb, used up to 960 bits
// (Solver_Parameters::apply_behaviour).
//
// Same formulas as the El path, block by block on the block's own grid:
//   T    = L_X^{-1} B         (B = bases block, n x w; L_X = Cholesky of X)
//   A_X_inv = T^T T           (lower triangle; El: Trsm + Syrk + MakeSymmetric)
//   Y_Q  = Y B
//   A_Y  = B^T Y_Q            (lower triangle; El: Gemm + Gemm + MakeSymmetric)
// then split into dim x dim sub-blocks of size num_points, as the El path
// does (A_Y's sub-blocks transposed). Each dot product is formed in one
// fixed-point accumulator (fastsolve::dotk) and rounded once. On a grid of
// p > 1 ranks, B, L_X and Y are gathered to every rank (B once, cached), the
// columns of T and Y_Q are split over the p ranks and all-gathered, and each
// rank forms its own local entries of the outputs.
//
// Accuracy: with limbs = GMP's limb count of El's precision (the default,
// e.g. 6 at 320 bits, 14 at 832) every output entry is a dot product of
// 64 limbs-bit inputs, accumulated exactly to 64 (limbs + 1) bits below its
// largest term and truncated once; El's BigFloat path rounds every product
// and every partial sum.

#include "sdpb_util/Timers/Timers.hxx"

#include <El.hpp>

#include <functional>
#include <array>
#include <cstdint>
#include <vector>

namespace Fixed_Width_Bilinear
{
  // A[parity][Q index][column block][row block]: a block_size x block_size
  // sub-block of the pairing, or (written by compute() when the
  // Schur stage keeps its own copy) only its diagonal, block_size x 1
  using Pairings = std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>;

  // The diagonal of a pairing's sub-block M (either form), as the column
  // El's GetDiagonal(M) copied into a DistMatrix is
  El::DistMatrix<El::BigFloat>
  sub_block_diagonal(const El::DistMatrix<El::BigFloat> &M);
  // Whether the pairings hold whole sub-blocks (true for no blocks)
  bool whole_sub_blocks(const Pairings &A);

  // limbs for a request: requested > 0 as given, else GMP's limb count of
  // El's current precision
  int limbs(int64_t requested);
  // limbs this build supports (2 .. 16, i.e. up to 1024 bits)
  bool supported(int limbs);

  // For each block index b (two per Q block, parity = b % 2, Q index b / 2):
  // bases_blocks[b] (n x w, w = dims[b / 2] * block_sizes[b / 2]),
  // X_cholesky_blocks[b] and Y_blocks[b] (n x n), all on the same grid.
  // Fills A_X_inv and A_Y as compute_A_X_inv and compute_A_Y do.
  void compute(const std::vector<size_t> &block_sizes,
               const std::vector<size_t> &dims,
               const std::vector<El::DistMatrix<El::BigFloat>> &X_cholesky_blocks,
               const std::vector<El::DistMatrix<El::BigFloat>> &Y_blocks,
               const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
               int limbs, Pairings &A_X_inv, Pairings &A_Y, Timers *timers);

  // The later fixed-width stages, each off by default (limbs, 0 = off),
  // set once by SDP_Solver::run from the options
  //   schur:    fixed_width_schur_complement (needs fixed_width_bilinear)
  //   products: fixed_width_products (XY and the corrector's dX dY)
  //   sums:     fixed_width_constraint_sums (Tr(A_p Z) and sum_p A_p a_p)
  //   cholesky: fixed_width_cholesky (the Choleskys of X and Y)
  struct Stage_Limbs
  {
    int schur = 0, products = 0, sums = 0, cholesky = 0;
  };
  Stage_Limbs &stage_limbs();

  // For the unit test: true makes compute() run its dense loops
  // instead of skipping the bases' zero rows (the results are the same bits)
  bool &dense_loops();

  // fixed_width_schur_complement: compute() keeps the lower triangles
  // of its pairings, with a hash of the El outputs it wrote. If they are
  // there and A_X_inv, A_Y still hash to the same value, fills the blocks of
  // the Schur complement as compute_schur_complement does (each rank its own
  // local entries, each entry one accumulation of its 8 products, rounded
  // once, then divided by 4 exactly; MakeSymmetric(LOWER)'s convention),
  // frees them and returns true; otherwise returns false (the caller uses El).
  // A consumer may pack and release each completed block immediately.
  using Schur_Matrix = El::DistMatrix<El::BigFloat>;
  using Schur_Fill = std::function<void(Schur_Matrix &)>;
  // The consumer supplies the storage where the producer forms this block.
  using Schur_Sink
    = std::function<void(const Schur_Matrix &, El::Int, const Schur_Fill &)>;
  bool
  schur_complement(const Pairings &A_X_inv, const Pairings &A_Y,
                   std::vector<El::DistMatrix<El::BigFloat>> &schur_blocks,
                   Timers *timers, const Schur_Sink &emit = {});
}
