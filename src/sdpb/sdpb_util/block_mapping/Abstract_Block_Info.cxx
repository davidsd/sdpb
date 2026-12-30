#include "Abstract_Block_Info.hxx"

#include "distribute_blocks.hxx"
#include "sdpb/sdpb_util/BuildString.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <sstream>

namespace Sdpb
{
Abstract_Block_Info::Abstract_Block_Info(
  const std::vector<Block_Cost> &block_costs,
  const std::function<std::ostream &(std::ostream &, size_t)> &print_block,
  const Verbosity &verbosity)
{
  const auto process_blocks = distribute_blocks(block_costs, mpi::Size());
  block_indices = process_blocks.at(mpi::Rank());

  if(verbosity >= Verbosity::debug && mpi::Rank() == 0)
    {
      std::vector<size_t> cost_by_index(block_costs.size());
      for(const auto &block : block_costs)
        cost_by_index.at(block.index) = block.cost;

      std::ostringstream os;
      os << "Blocks of each process\n"
         << "Process\tCost\tBlocks\n";
      for(size_t process = 0; process < process_blocks.size(); ++process)
        {
          size_t cost = 0;
          for(const size_t block : process_blocks[process])
            cost += cost_by_index.at(block);
          os << process << "\t" << cost << "\t{";
          const char *separator = "";
          for(const size_t block : process_blocks[process])
            {
              os << separator;
              print_block(os, block);
              separator = ", ";
            }
          os << "}\n";
        }
      Output(os.str());
    }
}
}
