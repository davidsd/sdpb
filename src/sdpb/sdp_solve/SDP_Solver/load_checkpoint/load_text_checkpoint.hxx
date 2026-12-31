#pragma once

#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/SDP_Solver/checkpoint_matrix.hxx"
#include "sdpb/sdp_solve/read_text_block.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <atomic>
#include <type_traits>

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
                          const bool has_working_basis,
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
    // For an SDP in a working basis, a solution has y in the original basis in
    // y.txt and y in the working basis in y_frame.txt. The iterate written for
    // a retry at higher precision has only y.txt, in the working basis, and no
    // out.txt.
    const auto y_working = checkpoint_directory / "y_frame.txt";
    const bool has_y_working = exists(y_working);
    SDPB_ASSERT(
      !has_y_working || has_working_basis, "The solution in ",
      checkpoint_directory,
      " is written in a working basis, but the SDP isn't. Start from "
      "the folder home/ of its checkpoint, which has the state in "
      "the original basis.");
    SDPB_ASSERT(!has_working_basis || has_y_working
                  || !exists(checkpoint_directory / "out.txt"),
                "The SDP is written in a working basis, but the solution in ",
                checkpoint_directory, " has no y_frame.txt");
    read_text_block(solver.y, has_y_working ? y_working
                                            : checkpoint_directory / "y.txt");

    // Only this complete text start used y.txt. A solution loaded from
    // y_frame.txt must never be retired as a precision retry.
    if constexpr(std::is_same_v<TState, SDP_Solver>)
      if(!has_y_working && components == Text_Components::vectors_and_matrices)
        solver.loaded_text_state = checkpoint_directory;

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
