#pragma once

#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/block_mapping/Abstract_Block_Info.hxx"
#include "sdpb/sdpb_util/block_mapping/MPI_Comm_Wrapper.hxx"
#include "sdpb/sdpb_util/block_mapping/distribute_blocks.hxx"

#include <filesystem>
#include <memory>
#include <optional>

namespace Sdpb
{
namespace Sdpa
{
class Block_Info final : public Abstract_Block_Info
{
public:
  size_t primal_dimension;
  // Dimensions for all SDP blocks.
  std::vector<size_t> block_dimensions;

  // A block that this process shares with others: they form its part of the
  // Schur complement together. The first of these processes owns the block and
  // does the rest of the work on it. The others have no blocks of their own.
  struct Shared_Block
  {
    size_t index;
    std::shared_ptr<const MPI_Comm_Wrapper> processes;
  };
  std::optional<Shared_Block> shared_block;

  [[nodiscard]]
  size_t num_blocks() const
  {
    return block_dimensions.size();
  }
  [[nodiscard]]
  size_t num_blocks_local() const
  {
    return block_indices.size();
  }

  [[nodiscard]] std::vector<std::vector<size_t>>
  process_blocks(size_t processes) const;

  // Helper functions to create Block_Info

  // Takes the same arguments as Block_Info::create() for an SDP directory
  static Block_Info
  create(const Environment &, const std::filesystem::path &sdp_path,
         const Verbosity &verbosity);
  Block_Info() = delete;

private:
  // Collective
  Block_Info(const size_t &primal_dimension,
             const std::vector<size_t> &block_dimensions,
             const std::vector<Block_Cost> &block_costs,
             const Block_Distribution &distribution,
             const Verbosity &verbosity);
};

}
}
