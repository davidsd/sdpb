#pragma once

// The blocks of this node that the Trsm_Pool shares (every block
// of a group with more than one rank), from the block mapping, the same on
// every rank of the node. Used by compute_Q() and the memory estimates.

#include "Trsm_Pool.hxx"
#include "sdp_solve/Block_Info.hxx"

#include <vector>

// width = the width of B (sdp.dual_objective_b.Height())
// group_heights: the Schur block sizes of every group of the node
inline std::vector<Trsm_Pool::Spec>
trsm_pool_specs(const Block_Info &block_info, const int width,
                std::vector<std::vector<int>> *group_heights = nullptr)
{
  std::vector<Trsm_Pool::Spec> specs;
  const auto &groups
    = block_info.block_mapping.mapping.at(block_info.node_index);
  for(size_t group_index = 0; group_index < groups.size(); ++group_index)
    {
      const auto &group = groups[group_index];
      std::vector<int> heights;
      for(size_t b = 0; b < group.block_indices.size(); ++b)
        {
          const size_t index = group.block_indices[b];
          heights.push_back(int(block_info.get_schur_block_size(index)));
          if(group.num_procs > 1)
            specs.push_back({index, heights.back(), width,
                             int(group.num_procs), group_index, int(b)});
        }
      if(group_heights != nullptr)
        group_heights->push_back(std::move(heights));
    }
  return specs;
}
