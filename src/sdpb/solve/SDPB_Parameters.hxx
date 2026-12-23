#pragma once

#include "sdpb/sdp_solve/Solver_Parameters.hxx"
#include "sdpb/sdp_solve/Write_Solution.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <boost/program_options.hpp>

#include <cstddef>
#include <filesystem>
#include <iosfwd>
#include <string>
#include <vector>

namespace Sdpb
{
// The settings of a solve, except the SDP itself. The constructor sets the
// defaults of sdpb's options, but no directories: then no files are written.
struct SDPB_Parameters
{
  // Precision, stopping criteria, memory limits and checkpoints:
  // - checkpoint_in: start from the checkpoint in this directory (binary or
  //   text), if there is one. Empty: don't.
  // - checkpoint_out: write checkpoints, block_timings and, with
  //   Verbosity::debug, <checkpoint_out>.profiling. Empty: none of them.
  //   Unless checkpoint_in is the same directory, a solve overwrites the
  //   checkpoints of earlier ones there: give each solve its own.
  Solver_Parameters solver;
  // Fail if solver.checkpoint_in is empty or has no checkpoint
  bool require_initial_checkpoint = false;
  // Don't write a checkpoint at the end of the solve (only every
  // solver.checkpoint_interval seconds, and if SIGTERM stops the solver after
  // the timing run)
  bool no_final_checkpoint = false;

  // For out.txt, out.json, iterations.json, c_minus_By/ and the parts of the
  // solution chosen by write_solution. Empty: none of them.
  std::filesystem::path out_directory;
  // An SDPA problem has only x, X and Y: y and z are ignored
  Write_Solution write_solution{"x,y"};
  // The program and its arguments: commandLine in out.json
  std::vector<std::string> command_arguments;

  // The minimum number of ranks that share a block. It must divide the
  // number of ranks on each node.
  size_t proc_granularity = 1;
  Verbosity verbosity = Verbosity::regular;

  explicit SDPB_Parameters(const Environment &env);
  // Command-line options that set these parameters, except those of `solver`:
  // solver.options(). Their defaults are the current values; for
  // write_solution, its input_string: set it to Write_Solution("x,y,z"), not
  // its members. The help texts are sdpb's: only sdpb derives the default
  // directories from the SDP's path.
  boost::program_options::options_description options();
};

std::ostream &operator<<(std::ostream &os, const SDPB_Parameters &p);
}
