#pragma once

#include "solve_once.hxx"
#include "write_timing.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "SDPB_Parameters.hxx"
#include "sdpb/sdpb_util/check_precision.hxx"
#include "sdpb/sdpb_util/malloc_trim.hxx"

#include <boost/date_time/posix_time/posix_time.hpp>

#include <chrono>
#include <filesystem>
#include <limits>
#include <memory>

namespace Sdpb
{
// block_timings that the user put into the SDP, else those next to the initial
// checkpoint, else an empty path
template <class TInput>
std::filesystem::path
get_block_timings_path(const TInput &input, const SDPB_Parameters &parameters)
{
  const auto sdp_block_timings_path = input.block_timings_path();
  if(exists(sdp_block_timings_path))
    return sdp_block_timings_path;

  const auto &checkpoint_in = parameters.solver.checkpoint_in;
  if(!checkpoint_in.empty() && exists(checkpoint_in / "block_timings"))
    return checkpoint_in / "block_timings";
  return {};
}

// solve(), for any input: see SDP_Path_Input
template <class TInput>
typename TInput::Solution
time_and_solve(const Environment &env, const TInput &input,
               const SDPB_Parameters &parameters)
{
  namespace fs = std::filesystem;
  using Layout = Block_Layout<typename TInput::Block_Info>;
  const auto start_time = std::chrono::high_resolution_clock::now();
  check_precision(parameters.solver.precision);
  const auto &checkpoint_in = parameters.solver.checkpoint_in;
  const auto &checkpoint_out = parameters.solver.checkpoint_out;

  prepare_out_directory(parameters.out_directory);
  const auto block_timings_path = get_block_timings_path(input, parameters);
  // block_timings: a path or a column
  const auto create_layout = [&](const auto &block_timings) {
    return std::make_shared<const Layout>(
      [&] { return input.create_block_info(env, block_timings, parameters); });
  };
  auto layout = create_layout(block_timings_path);
  // Only generate a block_timings file if
  // 1) We are running in parallel
  // 2) We did not load a block_timings file
  // 3) We are not going to load a checkpoint.
  if(El::mpi::Size(El::mpi::COMM_WORLD) > 1 && block_timings_path.empty()
     && (checkpoint_in.empty() || !exists(checkpoint_in / "checkpoint.0")))
    {
      if(parameters.verbosity >= Verbosity::regular && El::mpi::Rank() == 0)
        {
          El::Output(boost::posix_time::second_clock::local_time(),
                     " Start timing run");
        }
      SDPB_Parameters timing_parameters(parameters);
      timing_parameters.solver.max_iterations = 2;
      timing_parameters.no_final_checkpoint = true;
      timing_parameters.solver.checkpoint_interval
        = std::numeric_limits<int64_t>::max();
      timing_parameters.solver.max_runtime
        = std::numeric_limits<int64_t>::max();
      timing_parameters.solver.duality_gap_threshold = 0;
      timing_parameters.solver.primal_error_threshold = 0;
      timing_parameters.solver.dual_error_threshold = 0;
      timing_parameters.solver.min_primal_step = 0;
      timing_parameters.solver.min_dual_step = 0;
      if(timing_parameters.verbosity < Verbosity::debug)
        {
          timing_parameters.verbosity = Verbosity::none;
        }
      El::Matrix<int32_t> block_timings_ms;
      Timers timers(env, timing_parameters.verbosity);
      {
        auto solution = solve_once(env, input, timing_parameters, layout,
                                   start_time, timers, block_timings_ms, true);
        if(timing_run_is_final(solution.terminate_reason))
          {
            // If the solver converged after a single iteration,
            // there is no need for a second run.
            return solution;
          }
      }
      // Release memory back to OS (glibc-only)
      malloc_trim(env, timers);

      if(block_timings_ms.Height() == 0 && block_timings_ms.Width() == 0)
        {
          SDPB_RUNTIME_ERROR(
            "block_timings vector is empty, probably because timing run "
            "exited before completing two solver iterations.");
        }

      write_block_timings(timing_parameters.solver.checkpoint_out,
                          block_timings_ms, timing_parameters.verbosity);

      El::mpi::Barrier(El::mpi::COMM_WORLD);
      layout = create_layout(block_timings_ms);
    }
  else if(!block_timings_path.empty() && !checkpoint_out.empty()
          && block_timings_path != checkpoint_out / "block_timings")
    {
      if(El::mpi::Rank() == 0)
        {
          create_directories(checkpoint_out);
          copy_file(block_timings_path, checkpoint_out / "block_timings",
                    fs::copy_options::overwrite_existing);
        }
    }
  El::Matrix<int32_t> block_timings_ms;
  Timers timers(env, parameters.verbosity);
  return solve_once(env, input, parameters, layout, start_time, timers,
                    block_timings_ms, false);
}
}
