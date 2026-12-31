#include "Block_Info.hxx"

#include "parse_sdpa/parse_sdpa.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <optional>
#include <ostream>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
[[nodiscard]] std::vector<Block_Cost>
block_dimensions_to_costs(const std::vector<size_t> &block_dimensions)
{
  std::vector<Block_Cost> block_costs;
  block_costs.reserve(block_dimensions.size());
  // Between the work that grows like the cube of the size and that which is the
  // same for small blocks
  for(size_t block_index = 0; block_index < block_dimensions.size();
      ++block_index)
    {
      const auto cost
        = block_dimensions.at(block_index) * block_dimensions.at(block_index);
      block_costs.emplace_back(cost, block_index);
    }
  return block_costs;
}
}
namespace Sdpa
{
Block_Info::Block_Info(const size_t &primal_dimension,
                       const std::vector<size_t> &block_dimensions,
                       const std::vector<Block_Cost> &block_costs,
                       const Block_Distribution &distribution,
                       const Verbosity &verbosity)
    : Abstract_Block_Info(
        distribution.process_blocks, block_costs,
        [&block_dimensions](std::ostream &os,
                            const size_t block_index) -> auto & {
          return os << block_index << "(" << block_dimensions.at(block_index)
                    << ")";
        },
        verbosity),
      primal_dimension(primal_dimension),
      block_dimensions(block_dimensions)
{
  SDPB_ASSERT_EQUAL(block_dimensions.size(), block_costs.size());
  const size_t rank = mpi::Rank();
  const Block_Processes *mine = nullptr;
  for(const auto &shared : distribution.shared_blocks)
    {
      const size_t end = shared.first_process + shared.num_processes;
      if(shared.first_process <= rank && rank < end)
        mine = &shared;
      if(verbosity >= Verbosity::debug && rank == 0)
        Output("Processes ", shared.first_process, " to ", end - 1,
               " share block ", shared.block);
    }
  if(!distribution.shared_blocks.empty())
    {
      const auto comm = std::make_shared<MPI_Comm_Wrapper>();
      MPI_Comm_split(MPI_COMM_WORLD,
                     mine ? int(mine->first_process) : MPI_UNDEFINED,
                     int(rank), &comm->value.comm);
      if(mine)
        shared_block = {mine->block, comm};
    }
}

std::vector<std::vector<size_t>>
Block_Info::process_blocks(const size_t processes) const
{
  return distribute_and_share_blocks(
           block_dimensions_to_costs(block_dimensions), processes)
    .process_blocks;
}

Block_Info Block_Info::create(const Environment &, const fs::path &sdp_path,
                              const Verbosity &verbosity)
{
  std::optional<decltype(read_block_structure(sdp_path))> result;
  rethrow_on_all_processes("Reading the sizes of the blocks", [&] {
    result.emplace(read_block_structure(sdp_path));
  });
  const auto &structure = result.value();
  const auto primal_dimension = structure.m_dim;
  const auto block_dimensions = structure.solver_block_sizes;
  const auto block_costs = block_dimensions_to_costs(block_dimensions);
  return Block_Info(primal_dimension, block_dimensions, block_costs,
                    distribute_and_share_blocks(block_costs, mpi::Size()),
                    verbosity);
}

}
}
