#pragma once

#include "Block_Cost.hxx"
#include "Block_Map.hxx"

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <optional>
#include <tuple>
#include <vector>

namespace Sdpb
{
// Assigns each block to one rank, if no block costs more than the average
// rank's share; else nothing, and compute_block_grid_mapping() has to give
// some blocks several ranks.
//
// The blocks go, largest first, to the rank with the lowest cost so far. If
// several ranks have the same, then to the node with the lowest cost so far:
// the largest blocks, which need the most memory, are spread over the nodes.
// (compute_block_grid_mapping() fills the first node with them.)
inline std::optional<std::vector<std::vector<Block_Map>>>
compute_one_rank_mapping(const size_t procs_per_node, const size_t num_nodes,
                         std::vector<Block_Cost> block_costs)
{
  // Largest first
  std::sort(block_costs.rbegin(), block_costs.rend());
  const size_t total_cost
    = std::accumulate(block_costs.begin(), block_costs.end(), size_t(0),
                      [](const size_t sum, const Block_Cost &block) {
                        return sum + block.cost;
                      });
  const size_t num_procs = procs_per_node * num_nodes;
  if(!block_costs.empty() && num_procs * block_costs.front().cost > total_cost)
    return std::nullopt;

  std::vector<std::vector<Block_Map>> result(
    num_nodes, std::vector<Block_Map>(procs_per_node, Block_Map(1, 0, {})));
  std::vector<size_t> node_costs(num_nodes, 0);
  for(const auto &block : block_costs)
    {
      size_t best_node = 0;
      size_t best_rank = 0;
      const auto costs = [&](const size_t node, const size_t rank) {
        return std::make_tuple(result[node][rank].cost, node_costs[node]);
      };
      for(size_t node = 0; node < num_nodes; ++node)
        for(size_t rank = 0; rank < procs_per_node; ++rank)
          if(costs(node, rank) < costs(best_node, best_rank))
            {
              best_node = node;
              best_rank = rank;
            }
      auto &block_map = result[best_node][best_rank];
      block_map.cost += block.cost;
      block_map.block_indices.push_back(block.index);
      node_costs[best_node] += block.cost;
    }
  return result;
}
}
