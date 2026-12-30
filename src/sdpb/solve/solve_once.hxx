#pragma once

#include "SDPB_Parameters.hxx"
#include "SDP_Path_Input.hxx"
#include "make_solution.hxx"
#include "save_solution.hxx"
#include "write_out_json.hxx"
#include "write_out_txt.hxx"
#include "write_precision_request.hxx"
#include "write_profiling.hxx"
#include "sdpb/sdp_solve/save_checkpoint_in_original_basis.hxx"
#include "sdpb/sdp_solve/to_original_basis.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/save_c_minus_By.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpa_solve/memory_estimates.hxx"
#include "sdpb/sdpa_solve/sdpa_solve.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <chrono>
#include <filesystem>
#include <iostream>
#include <optional>
#include <type_traits>
#include <utility>

namespace Sdpb
{
// Fail before the solve, not after it. Collective, throws on all processes.
inline void
check_normalization(const SDPB_Parameters &parameters, const SDP &sdp)
{
  rethrow_on_all_processes("Checking the normalization", [&] {
    // The normalization is read only on rank 0
    if(mpi::Rank() != 0 || sdp.normalization.has_value())
      return;
    SDPB_ASSERT(parameters.out_directory.empty()
                  || !parameters.write_solution.vector_z,
                "Please provide SDP with valid normalization.json "
                "or exclude z from --writeSolution arguments.");
    SDPB_ASSERT(!sdp.working_basis.has_value(),
                "An SDP that is written in another basis than "
                "its input needs normalization.json.");
  });
}

inline SDP_Solver
create_solver(const SDPB_Parameters &parameters, const Block_Info &block_info,
              const SDP &sdp, std::optional<Solver_State> start,
              Timers &timers)
{
  Scoped_Timer solver_ctor_timer(timers, "SDP_Solver.ctor");
  return SDP_Solver(parameters.solver, parameters.verbosity,
                    parameters.require_initial_checkpoint, block_info, sdp,
                    std::move(start));
}

inline Sdpa::SDP_Solver
create_solver(const SDPB_Parameters &parameters,
              const Sdpa::Block_Info &block_info, const Sdpa::SDP &,
              std::optional<Sdpa::Solver_State> start, Timers &timers)
{
  Scoped_Timer solver_ctor_timer(timers, "SDP_Solver.ctor");
  return Sdpa::SDP_Solver(parameters.solver, parameters.verbosity,
                          parameters.require_initial_checkpoint, block_info,
                          std::move(start));
}

// Whether a solve with an answer should leave its state in the original basis
// besides the final checkpoint
inline bool
wants_original_basis(const SDPB_Parameters &parameters, const SDP &sdp)
{
  return sdp.working_basis.has_value() && !parameters.no_final_checkpoint
         && !parameters.solver.checkpoint_out.empty();
}

// Whether it can
inline bool
writes_original_basis(const SDPB_Parameters &parameters, const SDP &sdp)
{
  return wants_original_basis(parameters, sdp)
         && sdp.working_basis->encoding_scaling_factors.has_value();
}

// Say before the solve what will be missing after it
inline void
warn_if_no_original_basis(const SDPB_Parameters &parameters, const SDP &sdp)
{
  if(mpi::Rank() == 0 && wants_original_basis(parameters, sdp)
     && !writes_original_basis(parameters, sdp))
    SDPB_PRINT_WARNING(
      "The state in the original basis, ",
      parameters.solver.checkpoint_out / "home",
      ", will not be written: control.json of the SDP has no "
      "start_measure_blocks, so it is not known which weights were changed. "
      "An older pmp2sdp wrote this SDP.");
}

inline void save_checkpoint_in_original_basis(
  const std::filesystem::path &checkpoint, const Solution &solution,
  const SDP &sdp, const Block_Info &block_info, const Verbosity &verbosity,
  const boost::property_tree::ptree &parameters)
{
  const auto &data = solution.data();
  save_checkpoint_in_original_basis(checkpoint, data.state, sdp, block_info,
                                    data.original_functional, verbosity,
                                    parameters);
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
  result.put("verbosity", static_cast<int>(parameters.verbosity));
  return result;
}

// c - B.y at the final point, for spectrum. solver.run() writes the ones at
// checkpoints. Collective.
inline void write_c_minus_By(const SDP_Solver &solver, const SDP &sdp,
                             const Block_Info &block_info,
                             const SDPB_Parameters &parameters, Timers &timers)
{
  if(parameters.out_directory.empty())
    return;
  save_c_minus_By(parameters.out_directory / "c_minus_By" / "c_minus_By.json",
                  block_info, sdp, solver.y, parameters.verbosity, timers);
}

// If reading fails on one process, all throw. Collective.
template <class TInput, class TBlock_Info>
auto read_sdp(TInput &input, const TBlock_Info &block_info, Timers &timers)
{
  Scoped_Timer read_sdp_timer(timers, "read_sdp");
  std::optional<decltype(input.read_sdp(block_info, timers))> sdp;
  rethrow_on_all_processes("Reading the SDP", [&] {
    sdp.emplace(input.read_sdp(block_info, timers));
  });
  return std::move(sdp.value());
}

// Reads the SDP, runs the solver, writes the files. input: see SDP_Path_Input.
// warm_start: see solve().
// Collective.
template <class TInput>
typename TInput::Solution solve_once(
  const Environment &env, TInput &input, const SDPB_Parameters &parameters,
  std::optional<typename TInput::Solution> warm_start,
  const std::chrono::time_point<std::chrono::high_resolution_clock> &start_time)
{
  Timers timers(env, parameters.verbosity);
  Scoped_Timer solve_timer(timers, "sdpb.solve");
  if(parameters.verbosity >= Verbosity::regular)
    timers.start_tracking_matrix_memory(env);

  const auto &block_info = input.create_block_info(env, parameters.verbosity);
  if(warm_start.has_value())
    rethrow_on_all_processes("Checking warm start", [&] {
      check_warm_start(warm_start.value(), block_info);
    });
  auto start = take_state(std::move(warm_start));
  auto &&sdp = read_sdp(input, block_info, timers);
  // Only polynomial SDPs have a normalization, a working basis, the
  // precision request file and the c - B y output for spectrum.
  constexpr bool polynomial_sdp
    = std::is_same_v<typename TInput::Solution, Solution>;
  if constexpr(polynomial_sdp)
    {
      check_normalization(parameters, sdp);
      warn_if_no_original_basis(parameters, sdp);
    }
  if(parameters.verbosity >= Verbosity::debug)
    {
      print_allocation_message_per_node(env, "SDP", get_allocated_bytes(sdp));
    }

  auto solver
    = create_solver(parameters, block_info, sdp, std::move(start), timers);
  if(parameters.verbosity >= Verbosity::debug)
    {
      print_allocation_message_per_node(env, "SDP_Solver",
                                        get_allocated_bytes(solver));
    }

  if constexpr(polynomial_sdp)
    rethrow_on_all_processes("Checking the retry input", [&] {
      if(mpi::Rank() == 0)
        solver.retry_pending_retirement
          = check_retry_input(parameters.solver, solver);
    });
  if constexpr(std::is_same_v<TInput, SDP_Reference>)
    solver.written_checkpoints.swap(input.written_checkpoints);
  const auto parameters_tree = checkpoint_options(input.sdp_path, parameters);

  const auto iterations_json_path
    = parameters.out_directory.empty()
        ? std::filesystem::path()
        : parameters.out_directory / "iterations.json";
  const SDP_Solver_Terminate_Reason reason
    = solver.run(env, parameters.solver, parameters.verbosity, parameters_tree,
                 block_info, sdp, start_time, iterations_json_path, timers);

  if(parameters.verbosity >= Verbosity::regular && mpi::Rank() == 0)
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

  const auto &checkpoint_out = parameters.solver.checkpoint_out;
  if(!solver.checkpoint_is_current
     && (reason == SDP_Solver_Terminate_Reason::SIGTERM_Received
         || !parameters.no_final_checkpoint))
    {
      Scoped_Timer save_timer(timers, "save_checkpoint");
      solver.save_checkpoint(checkpoint_out, block_info, parameters.verbosity,
                             parameters_tree);
      solver.checkpoint_is_current = true;
    }

  if constexpr(std::is_same_v<TInput, SDP_Reference>)
    solver.written_checkpoints.swap(input.written_checkpoints);

  if constexpr(polynomial_sdp)
    if(reason == SDP_Solver_Terminate_Reason::HigherPrecisionNeeded)
      write_precision_request(checkpoint_out, block_info, solver, timers);

  // Without the time that writing the solution takes
  const auto runtime
    = std::chrono::duration_cast<std::chrono::seconds>(
        std::chrono::high_resolution_clock::now() - start_time)
        .count();
  // Before make_solution(), which takes y out of the solver
  if constexpr(polynomial_sdp)
    write_c_minus_By(solver, sdp, block_info, parameters, timers);
  auto solution = make_solution(solver, sdp, block_info, reason, timers);

  {
    Scoped_Timer save_timer(timers, "save_solution");
    save_solution(solution, sdp, parameters);
    if constexpr(polynomial_sdp)
      if(solve_status(reason).answered
         && writes_original_basis(parameters, sdp))
        save_checkpoint_in_original_basis(checkpoint_out, solution, sdp,
                                          block_info, parameters.verbosity,
                                          parameters_tree);
    write_out_txt(solution, runtime, parameters);
    write_out_json(solution, runtime, start_time, parameters, env);
    if constexpr(polynomial_sdp)
      if(mpi::Rank() == 0 && solve_status(reason).answered
         && !parameters.out_directory.empty())
        solver.retire_retry(checkpoint_out, block_info);
  }

  if(parameters.verbosity >= Verbosity::debug)
    {
      try
        {
          write_profiling(checkpoint_out, timers);
        }
      catch(std::exception &e)
        {
          SDPB_PRINT_WARNING("Cannot write profiling data: ", e.what());
        }
    }

  if(parameters.verbosity >= Verbosity::regular)
    {
      const auto peak = timers.matrix_memory_peak();
      if(mpi::Rank() == 0)
        Output("Peak active matrix memory: ", peak.bytes, " bytes on node ",
               peak.node, " at \"", peak.timer, "\"");
    }
  return solution;
}
}
