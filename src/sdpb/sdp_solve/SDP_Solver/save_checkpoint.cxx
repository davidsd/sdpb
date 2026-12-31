#include "save_binary_checkpoint.hxx"
#include "retire_text_state.hxx"
#include "../SDP_Solver.hxx"

#include <filesystem>
#include <boost/property_tree/json_parser.hpp>

namespace Sdpb
{
namespace fs = std::filesystem;

void write_binary_checkpoint_data(std::ofstream &checkpoint_stream,
                                  const SDP_Solver &solver)
{
  write_checkpoint_blocks(solver.x.blocks, checkpoint_stream);
  write_checkpoint_blocks(solver.X.blocks, checkpoint_stream);
  write_checkpoint_matrix(solver.y, checkpoint_stream);
  write_checkpoint_blocks(solver.Y.blocks, checkpoint_stream);
}

// Rank zero. A complete successor, even a periodic one, supersedes
// the request. A relaunch can finish the cleanup if interrupted here.
void SDP_Solver::retire_retry(const fs::path &checkpoint_directory,
                              const Block_Info &block_info)
{
  if(!retry_pending_retirement)
    return;
  const auto dir = checkpoint_directory / "higher_precision";
  remove(dir / "request.json");
  retire_text_state(dir / "iterate", block_info);
  if(is_empty(dir))
    remove(dir);
  retry_pending_retirement = false;
}

void SDP_Solver::save_checkpoint(
  const fs::path &checkpoint_directory, const Block_Info &block_info,
  const Verbosity &verbosity,
  const boost::property_tree::ptree &parameter_properties)
{
  save_binary_checkpoint(checkpoint_directory, block_info.block_indices,
                         verbosity, parameter_properties, problem, *this,
                         written_checkpoints);
  rethrow_on_all_processes("Retiring the consumed retry", [&] {
    if(mpi::Rank() == 0)
      retire_retry(checkpoint_directory, block_info);
  });
}
}
