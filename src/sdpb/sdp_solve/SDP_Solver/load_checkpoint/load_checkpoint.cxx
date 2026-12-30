#include "load_binary_checkpoint.hxx"
#include "load_text_checkpoint.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

void load_local_binary_data(SDP_Solver &solver,
                            std::ifstream &checkpoint_stream)
{
  read_checkpoint_blocks(solver.x.blocks, checkpoint_stream);
  read_checkpoint_blocks(solver.X.blocks, checkpoint_stream);
  read_checkpoint_matrix(solver.y, checkpoint_stream);
  read_checkpoint_blocks(solver.Y.blocks, checkpoint_stream);
}

bool SDP_Solver::load_checkpoint(const fs::path &checkpoint_directory,
                                 const Block_Info &block_info,
                                 const Verbosity &verbosity,
                                 const bool &require_initial_checkpoint)
{
  // An empty path is no directory, not the current one
  const bool valid_checkpoint
    = !checkpoint_directory.empty()
      && (load_binary_checkpoint(checkpoint_directory, verbosity, *this)
          || load_text_checkpoint(checkpoint_directory,
                                  block_info.block_indices, verbosity, *this));
  if(!valid_checkpoint && require_initial_checkpoint)
    {
      SDPB_RUNTIME_ERROR("Unable to load checkpoint from directory: ",
                         checkpoint_directory);
    }
  return valid_checkpoint;
}
}
