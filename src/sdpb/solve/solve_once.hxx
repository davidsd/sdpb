#pragma once

#include "SDPB_Parameters.hxx"
#include "make_solution.hxx"
#include "save_solution.hxx"
#include "write_out_json.hxx"
#include "write_out_txt.hxx"
#include "write_timing.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/save_c_minus_By.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpa_solve/memory_estimates.hxx"
#include "sdpb/sdpa_solve/sdpa_solve.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

#include <El.hpp>
#include <algorithm>
#include <array>
#include <chrono>
#include <filesystem>
#include <memory>
#include <vector>
#include <boost/date_time/posix_time/posix_time.hpp>

namespace Sdpb
{
// Fail before the solve, not after it. Collective, throws on all ranks.
inline void
check_normalization(const SDPB_Parameters &parameters, const SDP &sdp)
{
  std::array<int, 2> errors{};
  // The normalization is read only on rank 0
  if(El::mpi::Rank() == 0)
    {
      const auto &normalization = sdp.normalization;
      const bool is_missing = !normalization.has_value();
      errors[0] = is_missing && !parameters.out_directory.empty()
                  && parameters.write_solution.vector_z;
      errors[1] = !is_missing
                  && std::all_of(normalization->begin(), normalization->end(),
                                 [](const Boost_Float &n) { return n == 0; });
    }
  El::mpi::Broadcast(errors.data(), static_cast<int>(errors.size()), 0,
                     El::mpi::COMM_WORLD);
  if(errors[0] != 0)
    SDPB_RUNTIME_ERROR("Please provide SDP with valid normalization.json "
                       "or exclude z from --writeSolution arguments.");
  if(errors[1] != 0)
    SDPB_RUNTIME_ERROR("The SDP's normalization is zero");
}
inline void check_normalization(const SDPB_Parameters &, const Sdpa::SDP &) {}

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
checkpoint_options(const std::string &sdp_name,
                   const SDPB_Parameters &parameters)
{
  auto result = to_property_tree(parameters.solver);
  result.put("sdpDir", sdp_name);
  result.put("outDir", parameters.out_directory.string());
  result.put("noFinalCheckpoint", parameters.no_final_checkpoint);
  result.put("writeSolution", parameters.write_solution);
  result.put("procGranularity", parameters.proc_granularity);
  result.put("verbosity", static_cast<int>(parameters.verbosity));
  return result;
}

// c - B.y at the final point, for spectrum. solver.run() writes the ones at
// checkpoints.
inline void write_c_minus_By(const SDP_Solver &solver, const SDP &sdp,
                             const Block_Info &block_info,
                             const SDPB_Parameters &parameters, Timers &timers)
{
  if(parameters.out_directory.empty())
    return;
  save_c_minus_By(parameters.out_directory / "c_minus_By" / "c_minus_By.json",
                  block_info, sdp, solver.y, parameters.verbosity, timers);
}
inline void
write_c_minus_By(const Sdpa::SDP_Solver &, const Sdpa::SDP &,
                 const Sdpa::Block_Info &, const SDPB_Parameters &, Timers &)
{}

// The timing run (two iterations, without the stopping criteria) gives the
// final result if it stops before its maxIterations: then time_and_solve()
// returns it without the real run.
inline bool timing_run_is_final(const SDP_Solver_Terminate_Reason &reason)
{
  return reason != SDP_Solver_Terminate_Reason::MaxIterationsExceeded;
}

// Reads the SDP, runs the solver, writes the files. input: see SDP_Path_Input.
template <class TInput>
typename TInput::Solution solve_once(
  const Environment &env, const TInput &input,
  const SDPB_Parameters &parameters,
  const std::shared_ptr<const Block_Layout<typename TInput::Block_Info>>
    &layout,
  const typename TInput::Solution *warm_start,
  const std::chrono::time_point<std::chrono::high_resolution_clock> &start_time,
  Timers &timers, El::Matrix<int32_t> &block_timings_ms,
  const bool is_timing_run)
{
  Scoped_Timer solve_timer(timers, "sdpb.solve");

  const auto &block_info = layout->block_info;
  const auto &grid = layout->grid;

  const auto sdp = [&] {
    Scoped_Timer read_sdp_timer(timers, "read_sdp");
    return input.read_sdp(block_info, grid, timers);
  }();
  check_normalization(parameters, sdp);
  if(parameters.verbosity >= Verbosity::debug)
    {
      print_allocation_message_per_node(env, "SDP", get_allocated_bytes(sdp));
    }

  auto solver = create_solver(parameters, block_info, sdp, grid, timers);
  if(warm_start != nullptr)
    {
      set_start(solver, *warm_start);
      // A solve that loads a checkpoint of this one needs them. Not written if
      // set_start() throws: checkpoint_out may have an older checkpoint.
      std::vector<size_t> block_timings;
      for(const auto &block : block_info.block_costs)
        block_timings.push_back(block.cost);
      write_block_timings(parameters.solver.checkpoint_out, block_timings);
    }
  if(parameters.verbosity >= Verbosity::debug)
    {
      print_allocation_message_per_node(env, "SDP_Solver",
                                        get_allocated_bytes(solver));
    }

  const auto parameters_tree = checkpoint_options(input.name(), parameters);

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

  // On several ranks, a checkpoint of the timing run may fail to load: the
  // blocks may be distributed in another way by the next timing run
  if(!is_timing_run
     && (reason == SDP_Solver_Terminate_Reason::SIGTERM_Received
         || !parameters.no_final_checkpoint))
    {
      Scoped_Timer save_timer(timers, "save_checkpoint");
      solver.save_checkpoint(parameters.solver.checkpoint_out,
                             parameters.verbosity, parameters_tree);
    }

  auto solution = make_solution(solver, sdp, layout, reason);
  // A timing run that is not final doesn't write its result. If the real run
  // were killed, it would look like the final result. If checkpoint_in is
  // out_directory, the real run would read it as a text checkpoint.
  if(!is_timing_run || timing_run_is_final(reason))
    {
      Scoped_Timer save_timer(timers, "save_solution");
      const auto runtime
        = std::chrono::duration_cast<std::chrono::seconds>(
            std::chrono::high_resolution_clock::now() - start_time)
            .count();
      write_c_minus_By(solver, sdp, block_info, parameters, timers);
      write_out_txt(solution, runtime, parameters);
      save_solution(solution, sdp, parameters);
      write_out_json(solution, runtime, start_time, parameters, env);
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

  return solution;
}
}
