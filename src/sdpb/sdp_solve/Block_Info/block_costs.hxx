#pragma once

#include "matrix_sizes.hxx"
#include "sdpb/sdpb_util/block_mapping/Block_Cost.hxx"

#include <vector>

namespace Sdpb
{
// The cost of a block is about its number of multiplications in a step,
// so that all processes finish at about the same time.
// For a Schur complement block of size P and N = dual_dimension:
// P^2 N for L^{-1} B, and P N^2 / 2 for its part of Q = B^T S^{-1} B.
// The sizes alone decide, so that every run has the same distribution.
inline std::vector<Block_Cost>
block_costs_from_dimensions(const std::vector<size_t> &dimensions,
                            const std::vector<size_t> &num_points,
                            const size_t &dual_dimension)
{
  std::vector<Block_Cost> result;
  const auto schur_sizes = schur_block_sizes(dimensions, num_points);
  for(size_t block = 0; block < schur_sizes.size(); ++block)
    {
      const size_t schur_size = schur_sizes[block];
      result.emplace_back(schur_size * dual_dimension
                            * (2 * schur_size + dual_dimension),
                          block);
    }
  return result;
}
}
