#pragma once

#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/SDP_Solver/checkpoint_matrix.hxx"
#include "sdpb/sdp_solve/read_text_block.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <atomic>

namespace Sdpb
{
enum class Text_Components
{
  vectors,
  vectors_and_matrices
};

// Collective. If reading fails on one process, all throw.
// TState is an SDP_Solver or a Solver_State with storage for the requested components.
template <class TState>
bool load_text_checkpoint(const std::filesystem::path &checkpoint_directory,
                          const std::vector<size_t> &block_indices,
                          const Verbosity &verbosity, TState &solver,
                          const Text_Components components
                          = Text_Components::vectors_and_matrices)
{
  bool checkpoint_exists = false;
  rethrow_on_all_processes("Looking for a text checkpoint", [&] {
    if(mpi::Rank() == 0)
      checkpoint_exists = exists(checkpoint_directory / "x_0.txt");
  });
  mpi::Broadcast(checkpoint_exists, 0, mpi::COMM_WORLD);
  if(!checkpoint_exists)
    return false;

  if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
    {
      std::cout << "Loading text checkpoint from : " << checkpoint_directory
                << '\n';
    }

  std::atomic<int> num_symmetrized(0);
  rethrow_on_all_processes("Reading text checkpoint", [&] {
    read_text_block(solver.y, checkpoint_directory / "y.txt");

    parallel_for(block_indices.size(), [&](const size_t block) {
      const size_t block_index(block_indices.at(block));
      read_text_block(solver.x.blocks.at(block), checkpoint_directory, "x_",
                      block_index);
      if(components == Text_Components::vectors)
        return;
      for(size_t psd_block(0); psd_block < 2; ++psd_block)
        {
          const size_t psd_index = 2 * block_index + psd_block;
          auto &X_block = solver.X.get_block(block, psd_block);
          auto &Y_block = solver.Y.get_block(block, psd_block);
          // Constant constraints have empty odd parity blocks, so we do not
          // need to load them.
          if(X_block.Height() != 0)
            {
              read_text_block(X_block, checkpoint_directory, "X_matrix_",
                              psd_index);
              read_text_block(Y_block, checkpoint_directory, "Y_matrix_",
                              psd_index);
              num_symmetrized += int(restore_symmetry(X_block))
                                 + int(restore_symmetry(Y_block));
            }
        }
    });
  });

  const int total_symmetrized
    = mpi::AllReduce(num_symmetrized.load(), mpi::SUM, mpi::COMM_WORLD);
  if(total_symmetrized != 0 && verbosity >= Verbosity::regular
     && mpi::Rank() == 0)
    {
      std::cout << "Text checkpoint: " << total_symmetrized
                << " block(s) of X and Y were not symmetric, their lower "
                   "triangles are used.\n";
    }
  return true;
}
}
