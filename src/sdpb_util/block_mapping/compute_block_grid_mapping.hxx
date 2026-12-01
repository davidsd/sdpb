// Allocate blocks to MPI processes.  Blocks can be split among
// multiple processes, and multiple blocks can be assigned to a single
// process.  The algorithm ensures that all of the group's of processes
// do not cross node boundaries.

// With multiple nodes, this turns into a bin-packing problem.  The
// major difference from the classical bin-packing problem is that we
// have a fixed set of bins.  The capacity of each node is also
// somewhat elastic, in that we can cram more blocks into a node if
// they will not fit anywhere else.

// This algorithm starts by assigning blocks to nodes, where the
// number of procs for a given block is
//
//   num_procs=min(block_cost/average_cost,1)
//
// rounded down.  The block is assigned to the node with the most
// remaining spots.  This is a Worst Fit First method, which is
// usually not the first choice for bin-packing.  We do this because
// this method usually overloads these multi-cpu blocks.  Putting them
// on separate nodes means that, if there are any left-over procs,
// they can be separately allocated to these high cost blocks.
//
// It can happen that it will not fit on any node, because each node
// only has a few procs left.  In that case, the block will get
// assigned to whatever node has the most leftover procs.
//
// This will usually overload some procs, but guarantees that all
// blocks will get allocated somewhere.  This usually results in some
// left over procs on nodes.  We assign these left over procs to the
// highest cost block_map, where the cost is the total cost of all
// blocks divided by by the number of procs assigned to that
// block_map.
//
// If the block_map has multiple blocks, then instead of assiging more
// procs, we create a new block_map.  The blocks are then split
// between the old and new block_maps.
//
// This algorithm is certainly far from optimal.
//
// 1) When block_maps are split, they are not rebalanced amongst all
// the block_maps.
//
// 2) When large blocks are forced to fit into a node, there is no
// sharing of procs between the existing block_maps and the new entry.

#pragma once

#include "Block_Cost.hxx"
#include "Block_Map.hxx"
#include "sdpb_util/assert.hxx"

#include <algorithm>
#include <cmath>
#include <functional>
#include <queue>
#include <tuple>
#include <limits>
#include <numeric>
#include <optional>

inline std::vector<std::vector<Block_Map>>
compute_block_grid_mapping(const size_t &procs_per_node,
                           const size_t &num_nodes,
                           std::vector<Block_Cost> block_costs)
{
  //NB: we pass block_costs by value instead of const&, since we'll sort it.

  // Reverse sort, with largest first:
  std::sort(block_costs.rbegin(), block_costs.rend());

  // We do computations in integers to make sure that the results are
  // the same on different processers.
  const size_t total_cost(
    std::accumulate(block_costs.begin(), block_costs.end(), size_t(0),
                    [](const size_t &cost, const Block_Cost &element) {
                      return cost + element.cost;
                    }));
  const size_t num_procs(procs_per_node * num_nodes);
  std::vector<size_t> available_procs(num_nodes, procs_per_node);

  std::vector<std::vector<Block_Map>> result(num_nodes);

  auto multi_proc_end(std::find_if(
    block_costs.begin(), block_costs.end(), [&](const Block_Cost &block) {
      return num_procs * block.cost <= total_cost;
    }));

  size_t remaining_cost(total_cost), remaining_procs(num_procs);
  for(auto block(block_costs.begin()); block != multi_proc_end; ++block)
    {
      // Always add block_map's to the node with the most available
      // procs.  This is Worst Fit First.

      size_t max_available_node(std::distance(
        available_procs.begin(),
        std::max_element(available_procs.begin(), available_procs.end())));

      size_t procs_for_block = std::min(
        available_procs[max_available_node],
        std::max(size_t(1), size_t(block->cost * num_procs / total_cost)));
      Block_Map block_map(procs_for_block, block->cost, {block->index});
      result[max_available_node].push_back(block_map);
      available_procs[max_available_node] -= procs_for_block;
      remaining_cost -= block->cost;
      remaining_procs -= procs_for_block;
    }

  if(remaining_procs != num_procs)
    {
      size_t required_procs((remaining_cost * num_procs + (total_cost - 1))
                            / total_cost);
      size_t extra_procs(remaining_procs - required_procs);
      while(extra_procs > 0)
        {
          std::optional<std::vector<Block_Map>::iterator> max_element;
          size_t max_node;
          for(size_t node = 0; node < result.size(); ++node)
            {
              if(available_procs[node] > 0 && !result[node].empty())
                {
                  auto max_element_on_node(std::max_element(
                    result[node].begin(), result[node].end()));
                  if(!max_element.has_value()
                     || *max_element.value() < *max_element_on_node)
                    {
                      max_element = max_element_on_node;
                      max_node = node;
                    }
                }
            }
          if(max_element.has_value())
            {
              max_element.value()->num_procs += 1;
              --available_procs[max_node];
              --extra_procs;
            }
          else
            {
              break;
            }
        }
    }
  std::vector<std::vector<Block_Map>> available_block_maps(num_nodes);
  for(size_t node = 0; node < num_nodes; ++node)
    {
      available_block_maps[node].resize(available_procs[node]);
      for(auto &block : available_block_maps[node])
        {
          block.num_procs = 1;
        }
    }

  for(auto block(multi_proc_end); block != block_costs.end(); ++block)
    {
      size_t min_cost(std::numeric_limits<size_t>::max());
      std::optional<std::vector<Block_Map>::iterator> min_block;
      for(size_t node(0); node < num_nodes; ++node)
        {
          if(!available_block_maps[node].empty())
            {
              auto block_map
                = std::min_element(available_block_maps[node].begin(),
                                   available_block_maps[node].end());
              if(block_map->cost < min_cost)
                {
                  min_block = block_map;
                  min_cost = block_map->cost;
                }
            }
        }
      if(!min_block.has_value())
        {
          LOGIC_ERROR(
            "Unable to find any free processors for remaining blocks. ",
            DEBUG_STRING(block->index), DEBUG_STRING(block->cost));
        }
      min_block.value()->cost += block->cost;
      min_block.value()->block_indices.push_back(block->index);
    }
  for(size_t node = 0; node < num_nodes; ++node)
    for(auto &available : available_block_maps[node])
      {
        result[node].push_back(available);
      }
  return result;
}

// The largest cost per rank of a mapping, by its own costs
inline double
max_cost_per_proc(const std::vector<std::vector<Block_Map>> &mapping)
{
  double result = 0;
  for(const auto &node : mapping)
    for(const auto &block_map : node)
      if(block_map.num_procs > 0)
        result = std::max(result, static_cast<double>(block_map.cost)
                                    / block_map.num_procs);
  return result;
}

// The block layout of an SDPB call. compute_block_grid_mapping
// gives a block floor(cost * procs / total) ranks and then reserves
// ceil(rest * procs / total) ranks for the single-rank blocks, so its layout
// jumps when a block's share crosses an integer: on a large Ising problem
// (default encoding, one node of 128 ranks) the size map weights the 36 largest blocks 7%
// below the measured map, each gets 1.96 -> 1 rank instead of 2.09 -> 2, only
// 34 of them get a second one, and the two left on one rank carry twice the
// others' load: rows took 66.7 s against 55.6 s with the measured map.
// Here: for a target load per rank lam, a block costing more than lam gets
// ceil(cost / lam) ranks (on the node with most ranks free), the others are
// packed, largest first, into the remaining single-rank bins (each onto the
// least loaded), and ranks left over when there are more bins than blocks go
// to the multi-rank block with the largest cost per rank. lam runs over
// total / procs and every cost / p >= it (p up to procs_per_node); the layout
// with the smallest largest cost per rank is kept, and it replaces
// compute_block_grid_mapping's only when that is strictly smaller, so a call
// whose old layout is as good keeps it exactly.
inline std::vector<std::vector<Block_Map>>
compute_balanced_block_grid_mapping(const size_t &procs_per_node,
                                    const size_t &num_nodes,
                                    const std::vector<Block_Cost> &block_costs)
{
  auto best = compute_block_grid_mapping(procs_per_node, num_nodes,
                                         block_costs);
  double best_max = max_cost_per_proc(best);

  std::vector<Block_Cost> costs(block_costs);
  std::sort(costs.rbegin(), costs.rend());
  const size_t num_procs = procs_per_node * num_nodes;
  if(costs.empty() || num_procs == 0)
    return best;
  const double total = std::accumulate(
    costs.begin(), costs.end(), 0.0,
    [](const double s, const Block_Cost &c) { return s + c.cost; });
  const double mean = total / num_procs;

  std::vector<double> lambdas{mean};
  {
    // distinct costs only: blocks of one class give the same candidates
    std::vector<size_t> distinct;
    for(size_t b = 0; b < std::min(costs.size(), num_procs); ++b)
      if(distinct.empty() || distinct.back() != costs[b].cost)
        distinct.push_back(costs[b].cost);
    for(const auto c : distinct)
      for(size_t p = 1; p <= procs_per_node; ++p)
        {
          const double lam = static_cast<double>(c) / p;
          if(lam < mean)
            break;
          lambdas.push_back(lam);
        }
  }
  std::sort(lambdas.begin(), lambdas.end());
  lambdas.erase(std::unique(lambdas.begin(), lambdas.end()), lambdas.end());

  for(const double lam : lambdas)
    {
      std::vector<size_t> available(num_nodes, procs_per_node);
      std::vector<std::vector<Block_Map>> result(num_nodes);
      size_t first_single = 0;
      bool fits = true;
      for(; first_single < costs.size(); ++first_single)
        {
          const auto &block = costs[first_single];
          if(static_cast<double>(block.cost) <= lam * (1 + 1e-12))
            break;
          const size_t procs = static_cast<size_t>(
            std::ceil(static_cast<double>(block.cost) / lam - 1e-9));
          const size_t node = std::distance(
            available.begin(),
            std::max_element(available.begin(), available.end()));
          if(procs > available[node])
            {
              fits = false;
              break;
            }
          result[node].emplace_back(procs, block.cost,
                                    std::initializer_list<size_t>{block.index});
          available[node] -= procs;
        }
      if(!fits)
        continue;
      const size_t num_singles = costs.size() - first_single;
      size_t free_procs
        = std::accumulate(available.begin(), available.end(), size_t(0));
      // more bins than single blocks: the spare ranks to multi-rank blocks
      while(free_procs > num_singles)
        {
          Block_Map *target = nullptr;
          size_t target_node = 0;
          for(size_t node = 0; node < num_nodes; ++node)
            if(available[node] > 0)
              for(auto &block_map : result[node])
                if(target == nullptr || *target < block_map)
                  {
                    target = &block_map;
                    target_node = node;
                  }
          if(target == nullptr)
            break;
          ++target->num_procs;
          --available[target_node];
          --free_procs;
        }
      if(free_procs > num_singles || (free_procs == 0 && num_singles > 0))
        continue;
      std::vector<std::vector<Block_Map>> bins(num_nodes);
      for(size_t node = 0; node < num_nodes; ++node)
        bins[node].resize(available[node], Block_Map(1, 0, {}));
      {
        // least loaded bin first (ties: lowest node, then bin)
        using Slot = std::tuple<size_t, size_t, size_t>;
        std::priority_queue<Slot, std::vector<Slot>, std::greater<Slot>> heap;
        for(size_t node = 0; node < num_nodes; ++node)
          for(size_t bin = 0; bin < bins[node].size(); ++bin)
            heap.emplace(0, node, bin);
        for(size_t b = first_single; b < costs.size(); ++b)
          {
            auto [load, node, bin] = heap.top();
            heap.pop();
            auto &target = bins[node][bin];
            target.cost += costs[b].cost;
            target.block_indices.push_back(costs[b].index);
            heap.emplace(load + costs[b].cost, node, bin);
          }
      }
      for(size_t node = 0; node < num_nodes; ++node)
        for(auto &bin : bins[node])
          result[node].push_back(std::move(bin));
      const double candidate_max = max_cost_per_proc(result);
      if(candidate_max < best_max * (1 - 1e-12))
        {
          best_max = candidate_max;
          best = std::move(result);
        }
    }
  return best;
}
