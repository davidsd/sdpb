#include "sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdp_solve/Block_Info.hxx"
#include "sdpb_util/assert.hxx"

// A_Y[b] = Q[b]'^T A[b] Q[b]' for each block 0 <= b < Q.size()
// A_Y[b], A[b] denote the b-th blocks of A_Y,
// A, resp.

// Q[b]' = Q[b] \otimes 1, where \otimes denotes tensor product

// for each b, L.blocks[b], Q[b], Work[b], and A_Y.blocks[b]
// must have the structure described above for `tensorTransposeCongruence'

// El's BigFloat pairings (above the fixed-width kernels' 960 bits, and in
// outer_limits) use the Kronecker form:
// A_Y = Q^T Y Q with Q = bases_block = 1_dim (x) q, q the bilinear basis
// (k x m): sub-block (r, c) of A_Y is q^T Y_{r c} q, with Y_{r c} the k x k
// sub-block of Y. Only r >= c is computed (A_Y is symmetric), each with two
// products with q (k x k x m and m x k x m) instead of two products with the
// full dim k x dim m matrix Q, half of whose entries are zero: for dim = 2,
// 18 k^3 multiplications instead of 48 k^3 (m ~ 2 k); the gain grows with
// dim. Same matrix as before up to rounding (the same nonzero products).
//
// Every operation is an El call on views of the block, so blocks distributed
// over several ranks work as before, with less temporary memory than the
// full Y Q and Q^T Y Q.

static void compute_A_Y_kronecker(
  const Block_Info &block_info, const Paired_Block_Diagonal_Matrix &Y,
  const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_Y)
{
  A_Y[0].resize(bases_blocks.size() / 2);
  A_Y[1].resize(bases_blocks.size() / 2);

  for(size_t index(0); index < bases_blocks.size(); ++index)
    {
      auto &block(bases_blocks[index]);
      auto &Y_block(Y.blocks[index]);

      const size_t block_size(
        block_info.num_points.at(block_info.block_indices.at(index / 2))),
        dim(block_info.dimensions.at(block_info.block_indices.at(index / 2))),
        parity(index % 2), Q_index(index / 2);
      const El::Int m = block_size, n = block.Height(), k = n / dim;
      // SDPB's bases are always 1_dim (x) q (set_bases_blocks)
      ASSERT_EQUAL(k * El::Int(dim), n);
      ASSERT_EQUAL(block.Width(), El::Int(dim) * m);
      auto &A_Y_block(A_Y[parity][Q_index]);
      A_Y_block.resize(dim);
      for(size_t column_block = 0; column_block < dim; ++column_block)
        {
          A_Y_block[column_block].clear();
          A_Y_block[column_block].reserve(dim);
          for(size_t row_block = 0; row_block < dim; ++row_block)
            A_Y_block[column_block].emplace_back(block_size, block_size,
                                                 block.Grid());
        }

      // q: the first diagonal block of Q
      const El::DistMatrix<El::BigFloat> q(El::LockedView(block, 0, 0, k, m));
      El::DistMatrix<El::BigFloat> Y_q(k, m, block.Grid()),
        S(m, m, block.Grid());
      for(size_t c = 0; c < dim; ++c)
        for(size_t r = c; r < dim; ++r)
          {
            const El::DistMatrix<El::BigFloat> Y_rc(
              El::LockedView(Y_block, r * k, c * k, k, k));
            Gemm(El::Orientation::NORMAL, El::Orientation::NORMAL,
                 El::BigFloat(1), Y_rc, q, El::BigFloat(0), Y_q);
            Gemm(El::Orientation::TRANSPOSE, El::Orientation::NORMAL,
                 El::BigFloat(1), q, Y_q, El::BigFloat(0), S);
            if(r == c)
              {
                El::MakeSymmetric(El::UpperOrLower::LOWER, S);
                El::Copy(S, A_Y_block[c][c]);
              }
            else
              {
                // [column_block][row_block] is the sub-block (row_block,
                // column_block) of the symmetric matrix
                El::Copy(S, A_Y_block[c][r]);
                El::Transpose(S, A_Y_block[r][c]);
              }
          }
    }
}

void compute_A_Y(
  const Block_Info &block_info, const Paired_Block_Diagonal_Matrix &Y,
  const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_Y)
{
  compute_A_Y_kronecker(block_info, Y, bases_blocks, A_Y);
}
