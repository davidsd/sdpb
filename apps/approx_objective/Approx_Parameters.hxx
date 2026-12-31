#pragma once

#include "sdpb/sdp_solve/Solver_Parameters/Memory_Limit.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <filesystem>
#include <iostream>

namespace Sdpb
{
struct Approx_Parameters
{
  size_t precision;
  Memory_Limit max_memory;

  std::filesystem::path sdp_path, new_sdp_path, solution_dir, param_path;

  bool linear_only;

  Verbosity verbosity;

  // Initialized from Environment - MemAvailable
  String_To_Memory_Limit_Translator memory_limit_translator;

  Approx_Parameters(int argc, char *argv[], const Environment &env,
                    std::ostream &help_output);
  [[nodiscard]] bool is_valid() const { return !sdp_path.empty(); }
};

std::ostream &operator<<(std::ostream &os, const Approx_Parameters &p);
}
