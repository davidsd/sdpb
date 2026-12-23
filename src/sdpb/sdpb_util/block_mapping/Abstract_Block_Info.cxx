#include "Abstract_Block_Info.hxx"
#include "allocate_block_mapping.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>

namespace Sdpb
{
namespace fs = std::filesystem;

// Constructors

Abstract_Block_Info::Abstract_Block_Info(
  const Environment &env, const std::vector<Block_Cost> &block_costs,
  const size_t &proc_granularity,
  const std::function<std::ostream &(std::ostream &, size_t)> &print_block,
  const Verbosity &verbosity)
    : block_mapping(allocate_block_mapping(
        env, block_costs, proc_granularity, print_block, verbosity,
        mpi_group.value, mpi_comm.value, block_indices)),
      block_costs(block_costs),
      proc_granularity(proc_granularity),
      node_comm(env.comm_shared_mem),
      node_index(env.node_index())
{
  // Some sanity checks
  const int node_rank = node_comm.Rank();
  const int num_nodes = env.num_nodes();
  const int num_node_ranks = node_comm.Size();
  SDPB_ASSERT_EQUAL(num_nodes, block_mapping.mapping.size());
  SDPB_ASSERT_EQUAL(num_nodes, block_mapping.node_rank_to_group.size());
  SDPB_ASSERT_EQUAL(num_node_ranks,
               block_mapping.node_rank_to_group.at(node_index).size());
  const auto group_index = node_group_index();
  SDPB_ASSERT(
    this->block_indices
      == block_mapping.mapping.at(node_index).at(group_index).block_indices,
    "Wrong block indices", SDPB_DEBUG_STRING(node_index), SDPB_DEBUG_STRING(node_rank),
    SDPB_DEBUG_STRING(group_index));
}

size_t Abstract_Block_Info::node_group_index() const
{
  return block_mapping.node_rank_to_group.at(node_index).at(node_comm.Rank());
}
size_t Abstract_Block_Info::num_nodes() const
{
  return block_mapping.mapping.size();
}
bool Abstract_Block_Info::is_mapping_of(
  const Environment &env, const std::vector<Block_Cost> &other_costs) const
{
  const auto same_group = [](const Block_Map &a, const Block_Map &b) {
    return a.num_procs == b.num_procs && a.block_indices == b.block_indices;
  };
  const auto same_node
    = [&](const std::vector<Block_Map> &a, const std::vector<Block_Map> &b) {
        return std::equal(a.begin(), a.end(), b.begin(), b.end(), same_group);
      };
  const auto &mapping = block_mapping.mapping;
  const auto other = compute_block_mapping(env, other_costs, proc_granularity);
  return std::equal(mapping.begin(), mapping.end(), other.begin(), other.end(),
                    same_node);
}
}
