#pragma once

#include "sdpb/sdpa_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/read_text_block.hxx"
#include "sdpb/sdp_solve/SDP_Solver/load_checkpoint/read_text_state_record.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

namespace Sdpb
{
namespace Sdpa
{
inline bool
load_text_checkpoint(const std::filesystem::path &checkpoint_directory,
                     const std::vector<size_t> &block_indices,
                     const Verbosity &verbosity, SDP_Solver &solver)
{
  byte present = 0;
  rethrow_on_all_processes("Looking for SDPA text checkpoint", [&] {
    if(mpi::Rank() != 0)
      return;
    // SDPA states have no record. This refuses files of several states
    read_text_state_record(checkpoint_directory);
    present = exists(checkpoint_directory / "x.txt");
  });
  mpi::Broadcast(present, 0);
  if(!present)
    {
      return false;
    }

  if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
    {
      std::cout << "Loading text checkpoint from : " << checkpoint_directory
                << '\n';
    }

  rethrow_on_all_processes("Reading SDPA text checkpoint", [&] {
    read_text_block(solver.x, checkpoint_directory / "x.txt");
    for(size_t block = 0; block != block_indices.size(); ++block)
      {
        const auto block_index = block_indices.at(block);
        if(solver.X.blocks.at(block).Height() != 0)
          {
            read_text_block(solver.X.blocks.at(block), checkpoint_directory,
                            "X_matrix_", block_index);
            read_text_block(solver.Y.blocks.at(block), checkpoint_directory,
                            "Y_matrix_", block_index);
          }
      }
  });
  return true;
}
}
}
