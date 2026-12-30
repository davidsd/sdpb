#pragma once

#include "sdpb/sdpb_util/Verbosity.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"
#include <optional>

#include <chrono>
#include <cstdint>
#include <filesystem>
#include <string>

namespace Sdpb
{
enum class Primal_Errors
{
  matrix,
  matrix_and_vector
};
void print_header(const Verbosity &verbosity, Primal_Errors errors);

struct Repeated_Steps;
// At the end of the solve, if there are any
void print_num_repeated_steps(const Repeated_Steps &steps,
                              const Verbosity &verbosity);

struct Iteration_Values
{
  const BigFloat &primal_objective, &dual_objective, &duality_gap,
    &primal_error_P;
  std::optional<BigFloat> primal_error_p;
  const BigFloat &dual_error, &R_error;
  double direction_bits;
};
void print_iteration(
  const std::filesystem::path &iterations_json_path, const int &iteration,
  const BigFloat &mu, const BigFloat &primal_step_length,
  const BigFloat &dual_step_length, const BigFloat &beta_corrector,
  const Iteration_Values &values,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &solver_start_time,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &iteration_start_time,
  const BigFloat &Q_cond_number, const BigFloat &max_block_cond_number,
  const std::string &max_block_cond_number_name, const Verbosity &verbosity);
}
