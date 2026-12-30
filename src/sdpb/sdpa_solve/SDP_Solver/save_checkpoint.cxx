#include "../SDP_Solver.hxx"
#include "sdpb/sdp_solve/SDP_Solver/save_binary_checkpoint.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <filesystem>
#include <boost/property_tree/json_parser.hpp>

namespace Sdpb
{
namespace fs = std::filesystem;

// We use binary checkpointing because writing text does not write all
// of the necessary digits.  The GMP library sets it to one less than
// required for round-tripping.

namespace Sdpa
{
void write_binary_checkpoint_data(std::ofstream &checkpoint_stream,
                                  const SDP_Solver &solver)
{
  const auto bytes = to_checkpoint_bytes(solver.x);
  checkpoint_stream.write(reinterpret_cast<const char *>(bytes.data()),
                          std::streamsize(bytes.size()));
  write_checkpoint_blocks(solver.X.blocks, checkpoint_stream);
  write_checkpoint_blocks(solver.Y.blocks, checkpoint_stream);
}

void SDP_Solver::save_checkpoint(
  const fs::path &checkpoint_directory, const Block_Info &block_info,
  const Verbosity &verbosity,
  const boost::property_tree::ptree &parameter_properties)
{
  save_binary_checkpoint(checkpoint_directory, block_info.block_indices,
                         verbosity, parameter_properties, {}, *this,
                         written_checkpoints);
}
}
}
