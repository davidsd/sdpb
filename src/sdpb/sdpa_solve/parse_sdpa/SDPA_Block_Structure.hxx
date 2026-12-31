#pragma once

#include "sdpb/sdpb_util/assert.hxx"

#include <climits>
#include <vector>

namespace Sdpb
{
namespace Sdpa
{
struct SDPA_Block_Structure
{
  const size_t m_dim;
  // Can contain negative numbers which denote diagonal blocks.
  const std::vector<int> input_block_sizes;
  // All sizes are positive. Each input diagonal block is split into many 1x1 solver blocks.
  std::vector<size_t> solver_block_sizes;
  size_t num_solver_blocks;

private:
  std::vector<size_t> num_prev_blocks;

public:
  SDPA_Block_Structure(const size_t m, const size_t nblocks,
                       const std::vector<int> &block_sizes)
      : m_dim(m), input_block_sizes(block_sizes)
  {
    SDPB_ASSERT_EQUAL(nblocks, block_sizes.size());

    size_t prev_blocks = 0;
    for(const auto &block_size : block_sizes)
      {
        num_prev_blocks.push_back(prev_blocks);
        SDPB_ASSERT(block_size != 0 && block_size != INT_MIN,
                    SDPB_DEBUG_STRING(block_size));
        if(block_size > 0)
          {
            prev_blocks += 1;
            solver_block_sizes.push_back(block_size);
          }
        // if block_size is negative, this means a diagonal block.
        // We split it into many 1x1 blocks
        else
          {
            prev_blocks += -block_size;
            solver_block_sizes.insert(solver_block_sizes.end(), -block_size,
                                      1);
          }
      }
    num_solver_blocks = prev_blocks;
  }

  void
  get_element_position(const size_t input_block_index, const size_t input_i,
                       const size_t input_j,
                       // output parameters:
                       size_t &solver_block_index, size_t &i, size_t &j) const
  {
    const auto &block_size = input_block_sizes.at(input_block_index - 1);
    SDPB_ASSERT(block_size != 0);
    const auto size = size_t(std::abs(block_size));
    SDPB_ASSERT(input_i > 0 && input_i <= size && input_j > 0
                  && input_j <= size,
                SDPB_DEBUG_STRING(input_i), SDPB_DEBUG_STRING(input_j),
                SDPB_DEBUG_STRING(block_size));
    const auto prev_blocks = num_prev_blocks.at(input_block_index - 1);
    if(block_size > 0)
      {
        solver_block_index = prev_blocks;
        i = input_i - 1;
        j = input_j - 1;
      }
    else
      {
        // We represent a diagonal SDP block as a collection of 1x1 blocks.
        SDPB_ASSERT_EQUAL(input_i, input_j,
                          "Non-diagonal element found in diagonal SDP block!",
                          SDPB_DEBUG_STRING(input_block_index),
                          SDPB_DEBUG_STRING(block_size));
        solver_block_index = prev_blocks + input_i - 1;
        i = 0;
        j = 0;
      }
  }
};
}
}
