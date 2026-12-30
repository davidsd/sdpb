#pragma once

#include "Block_Cost.hxx"

#include <algorithm>
#include <vector>

namespace Sdpb
{
// The indices of each process's blocks, in increasing order. The blocks, in
// order of decreasing cost, go one by one to the process with the least cost
// so far. If there are fewer blocks than processes, some processes get none.
inline std::vector<std::vector<size_t>>
distribute_blocks(std::vector<Block_Cost> block_costs,
                  const size_t num_processes)
{
  std::sort(block_costs.rbegin(), block_costs.rend());
  std::vector<std::vector<size_t>> result(num_processes);
  std::vector<size_t> process_costs(num_processes, 0);
  for(const auto &block : block_costs)
    {
      const auto least
        = std::min_element(process_costs.begin(), process_costs.end());
      *least += block.cost;
      result.at(least - process_costs.begin()).push_back(block.index);
    }
  for(auto &block_indices : result)
    std::sort(block_indices.begin(), block_indices.end());
  return result;
}
}
