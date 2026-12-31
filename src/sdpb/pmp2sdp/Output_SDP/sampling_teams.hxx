#pragma once

#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/block_mapping/compute_block_grid_mapping.hxx"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace Sdpb
{
// Which ranks sample each matrix together: its owner first, then the ranks
// that help it.
//
// matrices: (global index, owner) of each. A matrix stays on the rank that
// read it. How many ranks it needs follows from the costs by the same rule
// as for the solver's blocks. The helpers are the ranks with the least to do
// themselves, and each helps with one matrix at most.
//
// Only a matrix that is expensive by itself gets helpers: a rank that owns
// several of medium cost can stay overloaded.
inline std::vector<std::vector<int>>
sampling_teams(int ranks, const std::vector<std::pair<size_t, int>> &matrices,
               const std::vector<size_t> &costs)
{
  SDPB_ASSERT_EQUAL(costs.size(), matrices.size());
  std::vector<Block_Cost> blocks;
  std::vector<size_t> load(ranks);
  std::vector<std::vector<int>> teams;
  for(size_t i = 0; i < matrices.size(); ++i)
    {
      const int owner = matrices[i].second;
      if(costs[i] > 0)
        blocks.emplace_back(costs[i], i);
      load.at(owner) += costs[i];
      teams.push_back({owner});
    }

  if(blocks.empty())
    return teams;
  const auto mapping = compute_block_grid_mapping(ranks, 1, std::move(blocks));
  std::vector<bool> busy(ranks);
  for(const auto &block : mapping.front())
    if(block.num_procs > 1)
      busy.at(teams.at(block.block_indices.at(0)).front()) = true;

  std::vector<int> available;
  for(int r = 0; r < ranks; ++r)
    if(!busy[r])
      available.push_back(r);
  std::stable_sort(available.begin(), available.end(),
                   [&](int a, int b) { return load[a] < load[b]; });
  size_t next = 0;
  for(const auto &block : mapping.front())
    for(size_t j = 1; j < block.num_procs; ++j)
      teams.at(block.block_indices.at(0)).push_back(available.at(next++));
  return teams;
}
}
