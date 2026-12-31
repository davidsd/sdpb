#pragma once

#include "Block_Cost.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <functional>
#include <ostream>
#include <vector>

namespace Sdpb
{
// Each block belongs to one process.
struct Abstract_Block_Info
{
  // Blocks of this process, in increasing order. There may be none.
  std::vector<size_t> block_indices;

protected:
  Abstract_Block_Info() = delete;

  // process_blocks: the blocks of each process. print_block writes the index
  // and the sizes of a block, for the list of blocks that rank 0 prints at
  // Verbosity::debug
  Abstract_Block_Info(
    const std::vector<std::vector<size_t>> &process_blocks,
    const std::vector<Block_Cost> &block_costs,
    const std::function<std::ostream &(std::ostream &, size_t)> &print_block,
    const Verbosity &verbosity);

  virtual ~Abstract_Block_Info() = default;
};
}
