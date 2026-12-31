#pragma once

#include "SDPB_Parameters.hxx"

#include <boost/program_options.hpp>

#include <filesystem>
#include <iostream>
#include <string>

namespace Sdpb
{
// A program that solves SDPs and has the command line of sdpb
struct SDP_Program
{
  // In --help and in the log
  std::string name;
  // Besides those of sdpb
  boost::program_options::options_description options;
  // Where to print --help and --version
  std::ostream &help_output = std::cout;
  // SDPs in SDPA format too
  bool accepts_sdpa = true;
};

struct SDPB_App_Parameters
{
  std::filesystem::path sdp_path;
  // Everything but the SDP and the program's own options
  SDPB_Parameters parameters;

  // Handles --help and --version. Collective, ends all processes if an option
  // is wrong.
  SDPB_App_Parameters(int argc, char **argv, const SDP_Program &program,
                      const Environment &env);
  // False after --help and --version
  [[nodiscard]] bool is_valid() const;
  // .dat, .dat-s, .dat.gz or .dat-s.gz
  [[nodiscard]] bool is_sdpa() const;
};

std::ostream &operator<<(std::ostream &os, const SDPB_App_Parameters &p);
}
