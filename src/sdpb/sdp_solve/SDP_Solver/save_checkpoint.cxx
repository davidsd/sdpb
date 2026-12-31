#include "save_binary_checkpoint.hxx"
#include "../SDP_Solver.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <filesystem>
#include <fstream>
#include <boost/property_tree/json_parser.hpp>

namespace Sdpb
{
namespace fs = std::filesystem;

void write_binary_checkpoint_data(std::ofstream &checkpoint_stream,
                                  const SDP_Solver &solver)
{
  // TODO: Write and read num of mpi procs, and procs_per_node.
  write_checkpoint_blocks(solver.x.blocks, checkpoint_stream);
  write_checkpoint_blocks(solver.X.blocks, checkpoint_stream);
  write_checkpoint_matrix(solver.y, checkpoint_stream);
  write_checkpoint_blocks(solver.Y.blocks, checkpoint_stream);
}

void SDP_Solver::save_checkpoint(
  const fs::path &checkpoint_directory, const Verbosity &verbosity,
  const boost::property_tree::ptree &parameter_properties)
{
  save_binary_checkpoint(checkpoint_directory, verbosity, parameter_properties,
                         *this);
}
}
