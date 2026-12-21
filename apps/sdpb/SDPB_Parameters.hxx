#pragma once

#include "sdpb/sdpb_util/Verbosity.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"

#include <El.hpp>
#include <filesystem>
#include <boost/property_tree/ptree.hpp>

#include <iostream>
#include <string>
#include <vector>

namespace Sdpb
{
struct SDPB_Parameters
{
  bool no_final_checkpoint;
  size_t proc_granularity = 1;
  bool require_initial_checkpoint = false;
  Write_Solution write_solution;

  Solver_Parameters solver;
  Verbosity verbosity;

  std::filesystem::path sdp_path, out_directory, param_path;
  // argv, written to out.json
  std::vector<std::string> command_line;

  SDPB_Parameters(int argc, char *argv[], const Environment &env);
  bool is_valid() const { return !sdp_path.empty(); }
  // .dat, .dat-s, .dat.gz or .dat-s.gz
  bool is_sdpa() const;
};

std::ostream &operator<<(std::ostream &os, const SDPB_Parameters &p);

boost::property_tree::ptree to_property_tree(const SDPB_Parameters &p);
}
