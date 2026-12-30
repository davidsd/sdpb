#include "load_text_checkpoint.hxx"
#include "sdpb/sdp_solve/SDP_Solver/load_checkpoint/load_binary_checkpoint.hxx"
#include "sdpb/sdpa_solve/SDP_Solver.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;
namespace Sdpa
{
bool SDP_Solver::load_checkpoint(const fs::path &checkpoint_directory,
                                 const Block_Info &block_info,
                                 const Verbosity &verbosity,
                                 const bool &require_initial_checkpoint)
{
  const auto layout = [&](const size_t processes) {
    return block_info.process_blocks(processes);
  };
  const auto read_data = [&](Checkpoint_Reader &reader, const int rank) {
    const auto square = [&](const size_t block, size_t) {
      const auto n = block_info.block_dimensions.at(block);
      return n * n;
    };
    reader.read_vector(x, rank);
    reader.read_blocks(X.blocks, 1, square);
    reader.read_blocks(Y.blocks, 1, square);
  };
  // An empty path is no directory, not the current one
  const bool valid_checkpoint
    = !checkpoint_directory.empty()
      && (load_binary_checkpoint(checkpoint_directory,
                                 block_info.block_indices, layout, verbosity,
                                 read_data)
          || load_text_checkpoint(checkpoint_directory,
                                  block_info.block_indices, verbosity, *this));
  if(!valid_checkpoint && require_initial_checkpoint)
    {
      SDPB_RUNTIME_ERROR("Unable to load checkpoint from directory: ",
                         checkpoint_directory);
    }
  // The trace calculation uses just one triangle, including on
  // the first iteration after loading either checkpoint format.
  if(valid_checkpoint)
    rethrow_on_all_processes("Restoring checkpoint symmetry", [&] {
      for(auto *M : {&X, &Y})
        for(auto &block : M->blocks)
          restore_symmetry(block);
    });
  return valid_checkpoint;
}
}
}
