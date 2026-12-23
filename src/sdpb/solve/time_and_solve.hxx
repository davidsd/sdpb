#pragma once

#include "create_block_info.hxx"
#include "solve_once.hxx"
#include "write_timing.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "SDPB_Parameters.hxx"
#include "sdpb/sdpb_util/malloc_trim.hxx"

#include <boost/date_time/posix_time/posix_time.hpp>

#include <chrono>
#include <filesystem>

namespace Sdpb
{
template <class TSolver>
void time_and_solve(
  const Environment &env, const std::filesystem::path &sdp_path,
  const SDPB_Parameters &parameters,
  const std::chrono::time_point<std::chrono::high_resolution_clock> &start_time)
{
  namespace fs = std::filesystem;
  const auto &checkpoint_in = parameters.solver.checkpoint_in;
  const auto &checkpoint_out = parameters.solver.checkpoint_out;

  prepare_out_directory(parameters.out_directory);
  const auto block_timings_path = get_block_timings_path(sdp_path, parameters);
  auto block_info = create_block_info<TSolver>(env, sdp_path, parameters,
                                               block_timings_path);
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
      const auto terminate_reason
        = solve<TSolver>(block_info, sdp_path, timing_parameters, env,
                         start_time, timers, block_timings_ms, true);
      if(timing_run_is_final(terminate_reason))
        {
          // If the solver converged after a single iteration,
          // there is no need for a second run.
          return;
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
      auto new_info = create_block_info<TSolver>(env, sdp_path, parameters,
                                                 block_timings_ms);
      swap(block_info, new_info);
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
  solve<TSolver>(block_info, sdp_path, parameters, env, start_time, timers,
                 block_timings_ms, false);
}
}
