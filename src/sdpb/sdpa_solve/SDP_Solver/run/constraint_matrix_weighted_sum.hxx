#pragma once

#include "sdpb/sdpa_solve/SDP.hxx"

#include <algorithm>

namespace Sdpb::Sdpa
{
// Set result to sum_p x_p F_p. Both SDPA readers store the upper
// triangle in row order. Each task owns one row and retains the order
// of summation over variables, even for one large dense block.
inline void constraint_matrix_weighted_sum(
  const std::vector<Constraint_Matrix> &constraints, const Matrix &x,
  Matrix &result)
{
  SDPB_ASSERT_EQUAL(constraints.size(), size_t(x.Height()));
  Zero(result);
  parallel_for(result.Height(), [&](const size_t i) {
    const auto row = static_cast<int64_t>(i);
    for(size_t p = 0; p < constraints.size(); ++p)
      {
        const auto &F = constraints.at(p);
        auto entry = std::lower_bound(
          F.begin(), F.end(), row,
          [](const Sparse_Entry &a, int64_t r) { return a.row < r; });
        if(entry == F.end() || entry->row != row)
          continue;
        const auto weight = x.Get(p, 0);
        for(; entry != F.end() && entry->row == row; ++entry)
          {
            const auto j = entry->column;
            result.Set(row, j, result.Get(row, j) + weight * entry->value);
          }
      }
  });
  MakeSymmetric(UpperOrLower::UPPER, result);
}

inline void constraint_matrix_weighted_sum(const SDP &sdp, const Matrix &x,
                                           Block_Diagonal_Matrix &result)
{
  // Distinct blocks can be filled concurrently.
  parallel_for(result.blocks.size(), [&](const size_t b) {
    constraint_matrix_weighted_sum(sdp.sdp_blocks_F.at(b), x,
                                   result.blocks.at(b));
  });
}
}
