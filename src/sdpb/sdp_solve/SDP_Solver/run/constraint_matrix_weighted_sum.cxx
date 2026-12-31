#include "constraint_matrix_weighted_sum.hxx"
#include "compute_residues_and_errors.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"

namespace Sdpb
{
namespace
{
// result = \sum_p a[p] A_p, where add_term(weight, basis, coefficients, sum)
// assigns or adds to sum the part of one pair (r,s) of a block. Here
//
// a[p] is a vector of length primalObjective.size() and the
// constraint matrices A_p are given by
//
//   A_(j,r,s,k) = \sum_{b \in blocks[j]}
//                     Block_b(v_{b,k} v_{b,k}^T \otimes E^{rs}),
//
// where v_{b,k} is the k-th column of bilinear_bases[b], as described
// in SDP.h.

template <class Add_Term>
void weighted_sum(const Block_Info &block_info,
                  const std::vector<Matrix> &bilinear_bases,
                  const Block_Vector &a, Paired_Block_Diagonal_Matrix &result,
                  const Add_Term &add_term)
{
  // Each task owns one parity of a block. Pairs write disjoint submatrices.
  parallel_for(result.blocks.size(), [&](const size_t index) {
    const size_t block_index = block_info.block_indices.at(index / 2);
    const size_t block_size = block_info.num_points.at(block_index);
    const auto &a_block = a.blocks.at(index / 2);
    const auto &basis = bilinear_bases.at(index);
    auto &result_block = result.blocks.at(index);

    parallel_for_each_pair(
      block_info.dimensions.at(block_index),
      [&](const size_t row, const size_t column) {
        const BigFloat weight(row == column ? 1 : 0.5);
        const auto coefficients
          = get_subvector(a_block, row, column, block_size);
        auto sum = get_submatrix(result_block, row, column, basis.Height());
        add_term(weight, basis, coefficients, sum);
      });
    MakeSymmetric(UpperOrLower::UPPER, result_block);
  });
}
}

void constraint_matrix_weighted_sum(const Block_Info &block_info,
                                    const std::vector<Matrix> &bilinear_bases,
                                    const Block_Vector &a,
                                    Paired_Block_Diagonal_Matrix &result)
{
  weighted_sum(
    block_info, bilinear_bases, a, result,
    [](const BigFloat &weight, const Matrix &basis, const auto &coefficients,
       auto &sum) { WeightedGram(weight, basis, coefficients, 0, sum); });
}

void compute_primal_residues_by_terms(
  const Block_Info &block_info, const std::vector<Matrix> &bilinear_bases,
  const Block_Vector &x, const Paired_Block_Diagonal_Matrix &X,
  Paired_Block_Diagonal_Matrix &result)
{
  SDPB_ASSERT(&X != &result, "Primal residues must not overwrite X");
  parallel_for(result.blocks.size(), [&](const size_t index) {
    Copy(X.blocks.at(index), result.blocks.at(index));
  });
  weighted_sum(block_info, bilinear_bases, x, result,
               [](const BigFloat &weight, const Matrix &basis,
                  const auto &coefficients, auto &sum) {
                 WeightedGramByTerms(weight, basis, coefficients, -1, sum);
               });
}
}
