#include "constraint_matrix_weighted_sum.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"

namespace Sdpb
{
// result = \sum_p a[p] A_p,
//
// where a[p] is a vector of length primalObjective.size() and the
// constraint matrices A_p are given by
//
//   A_(j,r,s,k) = \sum_{b \in blocks[j]}
//                     Block_b(v_{b,k} v_{b,k}^T \otimes E^{rs}),
//
// where v_{b,k} is the k-th column of bilinear_bases[b], as described
// in SDP.h.

void constraint_matrix_weighted_sum(const Block_Info &block_info,
                                    const SDP &sdp, const Block_Vector &a,
                                    Paired_Block_Diagonal_Matrix &result)
{
  parallel_for(result.blocks.size(), [&](const size_t index) {
    const size_t block_index(block_info.block_indices[index / 2]),
      block_size(block_info.num_points[block_index]);
    const auto &a_block = a.blocks[index / 2];
    const auto &bilinear_bases_block = sdp.bilinear_bases[index];
    auto &result_block = result.blocks[index];

    for_each_pair(
      block_info.dimensions[block_index],
      [&](const size_t row_block, const size_t column_block) {
        WeightedGram(
          BigFloat(column_block == row_block ? 1 : 0.5), bilinear_bases_block,
          get_subvector(a_block, row_block, column_block, block_size),
          BigFloat(0),
          get_submatrix(result_block, row_block, column_block,
                        bilinear_bases_block.Height()));
      });
    MakeSymmetric(UpperOrLower::UPPER, result_block);
  });
}
}
