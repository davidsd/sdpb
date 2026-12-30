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

// Consecutive processes that share the work on one block. The first one owns
// it.
struct Block_Processes
{
  size_t block, first_process, num_processes;
};

struct Block_Distribution
{
  // The blocks that each process owns, as from distribute_blocks()
  std::vector<std::vector<size_t>> process_blocks;
  std::vector<Block_Processes> shared_blocks;
};

// The largest block gets as many whole processes as its part of the total cost
// is worth, then the next one of what is left, while that is two or more.
// These processes have no other blocks. distribute_blocks() gives the other
// blocks to the other processes.
inline Block_Distribution
distribute_and_share_blocks(std::vector<Block_Cost> block_costs,
                            const size_t num_processes)
{
  std::sort(block_costs.begin(), block_costs.end());
  Block_Distribution result;
  size_t first_process = 0;
  double cost_left = 0;
  for(const auto &block : block_costs)
    cost_left += block.cost;
  while(!block_costs.empty())
    {
      const auto largest = block_costs.back();
      const size_t processes_left = num_processes - first_process,
                   at_most = processes_left - (block_costs.size() > 1);
      const size_t num_sharers
        = std::min(at_most, size_t(largest.cost / cost_left * processes_left));
      if(num_sharers < 2)
        break;
      block_costs.pop_back();
      cost_left -= largest.cost;
      result.shared_blocks.push_back(
        {largest.index, first_process, num_sharers});
      result.process_blocks.push_back({largest.index});
      result.process_blocks.resize(first_process += num_sharers);
    }
  for(auto &blocks :
      distribute_blocks(std::move(block_costs), num_processes - first_process))
    result.process_blocks.push_back(std::move(blocks));
  return result;
}
}
