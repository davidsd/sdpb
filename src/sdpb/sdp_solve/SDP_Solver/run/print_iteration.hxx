#pragma once

#include "sdpb/sdp_solve/SDP_Solver.hxx"

#include <chrono>
#include <filesystem>
#include <string>

namespace Sdpb
{
void print_header(const Verbosity &verbosity);
void print_iteration(
  const std::filesystem::path &iterations_json_path, const int &iteration,
  const BigFloat &mu, const BigFloat &primal_step_length,
  const BigFloat &dual_step_length, const BigFloat &beta_corrector,
  const SDP_Solver &sdp_solver,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &solver_start_time,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &iteration_start_time,
  const BigFloat &Q_cond_number, const BigFloat &max_block_cond_number,
  const std::string &max_block_cond_number_name, const Verbosity &verbosity);
}
