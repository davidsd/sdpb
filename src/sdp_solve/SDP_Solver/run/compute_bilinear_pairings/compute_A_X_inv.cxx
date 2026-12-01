#include "sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdp_solve/Block_Info.hxx"
#include "sdpb_util/assert.hxx"

// A_X_inv = bilinear_base^T X^{-1} bilinear_base for each block

// El's BigFloat pairings (above the fixed-width kernels' 960 bits, and in
// outer_limits) use the Kronecker form (5-7% faster a row on large Ising
// problems on this path; the same products up to El's summation order):
// A_X_inv = Q^T X^{-1} Q = (L^{-1} Q)^T (L^{-1} Q), with X = L L^T and
// Q = bases_block = 1_dim (x) q the block-diagonal matrix of dim copies of
// the bilinear basis q (k x m).
//
// The Kronecker structure of Q is used: column block c of Q is zero above
// row c k, so
//   W_c = L[c k:, c k:]^{-1} [q; 0; ...]       ((dim - c) k x m)
// is the nonzero part of column block c of L^{-1} Q, and
//   A_{r c} = W_r^T W_c[(r - c) k:, :]         (r >= c, m x m)
// (a Syrk for r == c). For dim = 2 this is 15 k^3 multiplications instead of
// the 24 k^3 of a Trsm and a Syrk on the full dim k x dim m matrix (m ~ 2 k),
// and the gain grows with dim. The result is the same matrix up to rounding
// (the same operations on the nonzero entries, grouped differently by El's
// Syrk panels and Gemm algorithms: bit for bit for blocks of at most 128
// rows on 1 x p grids).
//
// Every operation is an El call on views of the block, so blocks distributed
// over several ranks work as before; no additional memory (the W_c take the
// place of the full L^{-1} Q).

static void compute_A_X_inv_kronecker(
  const Block_Info &block_info, const Paired_Block_Diagonal_Matrix &X_cholesky,
  const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_X_inv)
{
  A_X_inv[0].resize(bases_blocks.size());
  A_X_inv[1].resize(bases_blocks.size());

  for(size_t index(0); index < bases_blocks.size(); ++index)
    {
      auto &block(bases_blocks[index]);
      auto &X_cholesky_block(X_cholesky.blocks[index]);

      const size_t block_size(
        block_info.num_points.at(block_info.block_indices.at(index / 2))),
        dim(block_info.dimensions.at(block_info.block_indices.at(index / 2)));
      const El::Int m = block_size, n = block.Height(), k = n / dim;
      // SDPB's bases are always 1_dim (x) q (set_bases_blocks)
      ASSERT_EQUAL(k * El::Int(dim), n);
      ASSERT_EQUAL(block.Width(), El::Int(dim) * m);

      const size_t parity(index % 2), Q_index(index / 2);
      auto &A_X_inv_block(A_X_inv[parity][Q_index]);
      A_X_inv_block.resize(dim);
      for(size_t column_block = 0; column_block < dim; ++column_block)
        {
          A_X_inv_block[column_block].clear();
          A_X_inv_block[column_block].reserve(dim);
          for(size_t row_block = 0; row_block < dim; ++row_block)
            {
              A_X_inv_block[column_block].emplace_back(block_size, block_size,
                                                       block.Grid());
              A_X_inv_block[column_block].back().Align(0, 0);
            }
        }

      // W_c = L[c k:, c k:]^{-1} Q[c k:, c m:(c+1) m]
      std::vector<El::DistMatrix<El::BigFloat>> W;
      W.reserve(dim);
      for(size_t c = 0; c < dim; ++c)
        {
          W.emplace_back(block.Grid());
          const El::DistMatrix<El::BigFloat> Q_c(
            El::LockedView(block, c * k, c * m, n - c * k, m));
          El::Copy(Q_c, W.back());
          const El::DistMatrix<El::BigFloat> L_c(El::LockedView(
            X_cholesky_block, c * k, c * k, n - c * k, n - c * k));
          El::Trsm(El::LeftOrRight::LEFT, El::UpperOrLowerNS::LOWER,
                   El::Orientation::NORMAL, El::UnitOrNonUnit::NON_UNIT,
                   El::BigFloat(1), L_c, W.back(), false, El::TRSM_LARGE);
        }

      for(size_t c = 0; c < dim; ++c)
        for(size_t r = c; r < dim; ++r)
          {
            // A_{r c} = W_r^T W_c[(r - c) k:, :]
            El::DistMatrix<El::BigFloat> S(m, m, block.Grid());
            if(r == c)
              {
                El::Zero(S);
                El::Syrk(El::UpperOrLowerNS::LOWER,
                         El::Orientation::TRANSPOSE, El::BigFloat(1), W[c],
                         El::BigFloat(0), S);
                El::MakeSymmetric(El::UpperOrLower::LOWER, S);
                El::Copy(S, A_X_inv_block[c][c]);
              }
            else
              {
                const El::DistMatrix<El::BigFloat> W_c_lower(
                  El::LockedView(W[c], (r - c) * k, 0, n - r * k, m));
                El::Gemm(El::Orientation::TRANSPOSE, El::Orientation::NORMAL,
                         El::BigFloat(1), W[r], W_c_lower, El::BigFloat(0),
                         S);
                // [column_block][row_block] is the sub-block (column_block,
                // row_block) of the symmetric matrix
                El::Copy(S, A_X_inv_block[r][c]);
                El::Transpose(S, A_X_inv_block[c][r]);
              }
          }
    }
}

void compute_A_X_inv(
  const Block_Info &block_info, const Paired_Block_Diagonal_Matrix &X_cholesky,
  const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_X_inv)
{
  compute_A_X_inv_kronecker(block_info, X_cholesky, bases_blocks, A_X_inv);
}
