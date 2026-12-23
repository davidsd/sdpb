#pragma once

#include "SDPB_Parameters.hxx"
#include "save_solution.hxx"
#include "write_out_json.hxx"
#include "write_timing.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpa_solve/memory_estimates.hxx"
#include "sdpb/sdpa_solve/sdpa_solve.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

#include <El.hpp>
#include <csignal>
#include <filesystem>
#include <boost/date_time/posix_time/posix_time.hpp>

namespace Sdpb
{
inline SDP
read_sdp(const std::filesystem::path &sdp_path,
         const SDPB_Parameters &parameters, const Block_Info &block_info,
         const El::Grid &grid, Timers &timers)
{
  Scoped_Timer read_sdp_timer(timers, "read_sdp");
  SDP sdp(sdp_path, block_info, grid, timers);
  if(El::mpi::Rank() == 0 && parameters.write_solution.vector_z)
    {
      SDPB_ASSERT(sdp.normalization.has_value(),
             "Please provide SDP with valid normalization.json "
             "or exclude z from --writeSolution arguments.");
    }
  return sdp;
}

inline Sdpb::Sdpa::SDP
read_sdp(const std::filesystem::path &sdp_path, const SDPB_Parameters &,
         const Sdpb::Sdpa::Block_Info &block_info, const El::Grid &grid,
         Timers &timers)
{
  Scoped_Timer read_sdp_timer(timers, "read_sdp");
  return Sdpb::Sdpa::SDP(sdp_path, block_info, grid, timers);
}

inline SDP_Solver
create_solver(const SDPB_Parameters &parameters, const Block_Info &block_info,
              const SDP &sdp, const El::Grid &grid, Timers &timers)
{
  Scoped_Timer solver_ctor_timer(timers, "SDP_Solver.ctor");
  return SDP_Solver(parameters.solver, parameters.verbosity,
                    parameters.require_initial_checkpoint, block_info, grid,
                    sdp.dual_objective_b.Height());
}

inline Sdpb::Sdpa::SDP_Solver
create_solver(const SDPB_Parameters &parameters,
              const Sdpb::Sdpa::Block_Info &block_info,
              [[maybe_unused]] const Sdpb::Sdpa::SDP &, const El::Grid &grid,
              Timers &timers)
{
  Scoped_Timer solver_ctor_timer(timers, "SDP_Solver.ctor");
  return Sdpb::Sdpa::SDP_Solver(parameters.solver, parameters.verbosity,
                                parameters.require_initial_checkpoint,
                                block_info, grid);
}

// options in checkpoint.json
inline boost::property_tree::ptree
checkpoint_options(const std::filesystem::path &sdp_path,
                   const SDPB_Parameters &parameters)
{
  auto result = to_property_tree(parameters.solver);
  result.put("sdpDir", sdp_path.string());
  result.put("outDir", parameters.out_directory.string());
  result.put("noFinalCheckpoint", parameters.no_final_checkpoint);
  result.put("writeSolution", parameters.write_solution);
  result.put("procGranularity", parameters.proc_granularity);
  result.put("verbosity", static_cast<int>(parameters.verbosity));
  return result;
}

// The timing run (two iterations, without the stopping criteria) gives the
// final result if it stops before its maxIterations: then time_and_solve()
// returns without the real run.
inline bool timing_run_is_final(const SDP_Solver_Terminate_Reason &reason)
{
  return reason != SDP_Solver_Terminate_Reason::MaxIterationsExceeded;
}

template <class TSolver>
SDP_Solver_Terminate_Reason
solve(const typename TSolver::Block_Info_Type &block_info,
      const std::filesystem::path &sdp_path, const SDPB_Parameters &parameters,
      const Environment &env,
      const std::chrono::time_point<std::chrono::high_resolution_clock>
        &start_time,
      Timers &timers, El::Matrix<int32_t> &block_timings_ms,
      const bool is_timing_run)
{
  Scoped_Timer solve_timer(timers, "sdpb.solve");

  El::Grid grid(block_info.mpi_comm.value);

  auto sdp = read_sdp(sdp_path, parameters, block_info, grid, timers);
  if(parameters.verbosity >= Verbosity::debug)
    {
      print_allocation_message_per_node(env, "SDP", get_allocated_bytes(sdp));
    }

  auto solver = create_solver(parameters, block_info, sdp, grid, timers);
  if(parameters.verbosity >= Verbosity::debug)
    {
      print_allocation_message_per_node(env, "SDP_Solver",
                                        get_allocated_bytes(solver));
    }

  const auto parameters_tree = checkpoint_options(sdp_path, parameters);

  const auto iterations_json_path
    = parameters.out_directory.empty()
        ? std::filesystem::path()
        : parameters.out_directory / "iterations.json";
  SDP_Solver_Terminate_Reason reason(solver.run(
    env, parameters.solver, parameters.verbosity, parameters_tree, block_info,
    sdp, grid, start_time, iterations_json_path, timers, block_timings_ms));

  if(parameters.verbosity >= Verbosity::regular && El::mpi::Rank() == 0)
    {
      set_stream_precision(std::cout);
      std::cout << "-----" << reason << "-----\n"
                << '\n'
                << "primalObjective = " << solver.primal_objective << '\n'
                << "dualObjective   = " << solver.dual_objective << '\n'
                << "dualityGap      = " << solver.duality_gap << '\n'
                << "primalError     = " << primal_error(solver) << '\n'
                << "dualError       = " << solver.dual_error << '\n'
                << '\n';
    }

  if(reason == SDP_Solver_Terminate_Reason::SIGTERM_Received
     || !parameters.no_final_checkpoint)
    {
      Scoped_Timer save_timer(timers, "save_checkpoint");
      solver.save_checkpoint(parameters.solver.checkpoint_out,
                             parameters.verbosity, parameters_tree);
    }

  {
    Scoped_Timer save_timer(timers, "save_solution");
    const auto runtime = std::chrono::duration_cast<std::chrono::seconds>(
                     std::chrono::high_resolution_clock::now() - start_time)
                     .count();
    save_solution(solver, block_info, sdp, parameters, reason, runtime);
    // out.json never stands for an unfinished run: after a timing run that is
    // not final, it waits for the real run.
    if(!is_timing_run || timing_run_is_final(reason))
      write_out_json(solver, reason, runtime, start_time, parameters, env);
  }

  if(parameters.verbosity >= Verbosity::debug)
    {
      try
        {
          write_profiling(parameters.solver.checkpoint_out, timers);
        }
      catch(std::exception &e)
        {
          El::Output("An exception has been thrown in write_profiling():");
          El::ReportException(e);
        }
    }

  if(reason == SDP_Solver_Terminate_Reason::SIGTERM_Received)
    {
      if(El::mpi::Rank() == 0)
        El::Output("Received SIGTERM, exiting gracefully...");
      MPI_Finalize();
      std::exit(SIGTERM);
    }
  return reason;
}
}
