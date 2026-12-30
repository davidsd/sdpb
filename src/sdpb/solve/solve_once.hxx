#pragma once

#include "SDPB_Parameters.hxx"
#include "make_solution.hxx"
#include "save_solution.hxx"
#include "write_out_json.hxx"
#include "write_out_txt.hxx"
#include "write_profiling.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/save_c_minus_By.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include "sdpb/sdpa_solve/memory_estimates.hxx"
#include <type_traits>
#include <algorithm>
#include <array>
#include <chrono>
#include <filesystem>
#include <optional>
#include <utility>

namespace Sdpb
{
// Fail before the solve, not after it. Collective, throws on all ranks.
inline void
check_normalization(const SDPB_Parameters &parameters, const SDP &sdp)
{
  std::array<int, 2> errors{};
  // The normalization is read only on rank 0
  if(mpi::Rank() == 0)
    {
      const auto &normalization = sdp.normalization;
      const bool is_missing = !normalization.has_value();
      errors[0] = is_missing && !parameters.out_directory.empty()
                  && parameters.write_solution.vector_z;
      errors[1] = !is_missing
                  && std::all_of(normalization->begin(), normalization->end(),
                                 [](const Boost_Float &n) { return n == 0; });
    }
  mpi::Broadcast(errors.data(), static_cast<int>(errors.size()), 0,
                 mpi::COMM_WORLD);
  if(errors[0] != 0)
    SDPB_RUNTIME_ERROR("Please provide SDP with valid normalization.json "
                       "or exclude z from --writeSolution arguments.");
  if(errors[1] != 0)
    SDPB_RUNTIME_ERROR("The SDP's normalization is zero");
}

inline SDP_Solver
create_solver(const SDPB_Parameters &parameters, const Block_Info &block_info,
              const SDP &sdp, Timers &timers)
{
  Scoped_Timer solver_ctor_timer(timers, "SDP_Solver.ctor");
  return SDP_Solver(parameters.solver, parameters.verbosity,
                    parameters.require_initial_checkpoint, block_info,
                    sdp.dual_objective_b.Height());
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

// If reading fails on one process, all throw. Collective.
template <class TInput, class TBlock_Info>
auto read_sdp(const TInput &input, const TBlock_Info &block_info,
              Timers &timers)
{
  Scoped_Timer read_sdp_timer(timers, "read_sdp");
  std::optional<decltype(input.read_sdp(block_info, timers))> sdp;
  rethrow_on_all_processes("Reading the SDP", [&] {
    sdp.emplace(input.read_sdp(block_info, timers));
  });
  return std::move(sdp.value());
}

// Reads the SDP, runs the solver, writes the files. input: see SDP_Path_Input.
template <class TInput>
typename TInput::Solution
solve_once(const Environment &env, const TInput &input,
           const SDPB_Parameters &parameters,
           const typename TInput::Solution *warm_start,
           const std::chrono::time_point<std::chrono::high_resolution_clock>
             &start_time)
{
  Timers timers(env, parameters.verbosity);
  Scoped_Timer solve_timer(timers, "sdpb.solve");

  const auto block_info = input.create_block_info(env, parameters.verbosity);
  constexpr bool polynomial
    = std::is_same_v<typename TInput::Solution, Solution>;
  const auto sdp = read_sdp(input, block_info, timers);
  if constexpr(polynomial)
    {
      if(warm_start)
        rethrow_on_all_processes("Checking warm_start", [&] {
          const auto &data = warm_start->data();
          SDPB_ASSERT(data.precision == gmp::Precision(),
                      "warm_start has incompatible precision");
          SDPB_ASSERT(data.block_info.dimensions == block_info.dimensions
                        && data.block_info.num_points == block_info.num_points
                        && data.block_info.block_indices
                             == block_info.block_indices,
                      "warm_start is the solution of an SDP with other block "
                      "sizes or distribution");
          const auto dimension
            = static_cast<size_t>(sdp.dual_objective_b.Height());
          SDPB_ASSERT(data.dual_dimension == dimension,
                      "warm_start has N=", data.dual_dimension,
                      ", the SDP has N=", dimension);
          SDPB_ASSERT_EQUAL(warm_start->y.size(), dimension,
                            "warm_start.y was resized");
        });
      check_normalization(parameters, sdp);
    }
  if(parameters.verbosity >= Verbosity::debug)
    {
      print_allocation_message_per_node(env, "SDP", get_allocated_bytes(sdp));
    }

  auto solver = [&] {
    if constexpr(polynomial)
      return create_solver(parameters, block_info, sdp, timers);
    else
      {
        Scoped_Timer solver_ctor_timer(timers, "SDP_Solver.ctor");
        std::optional<Sdpa::Solver_State> start;
        if(warm_start)
          {
            const auto &data = warm_start->data();
            SDPB_ASSERT(
              block_info.primal_dimension == data.block_info.primal_dimension
                && block_info.block_dimensions
                     == data.block_info.block_dimensions
                && block_info.block_indices == data.block_info.block_indices,
              "warm_start is the solution of an SDP with other block sizes or "
              "another number of variables");
            SDPB_ASSERT(data.precision == gmp::Precision(),
                        "warm_start has incompatible precision");
            rethrow_on_all_processes("Checking warm_start.x", [&] {
              SDPB_ASSERT(block_info.primal_dimension == warm_start->x.size(),
                          "warm_start has ", warm_start->x.size(),
                          " variables x, the SDP has ",
                          block_info.primal_dimension);
            });
            start = data.state;
            start->x = to_column(warm_start->x);
          }
        return Sdpa::SDP_Solver(parameters.solver, parameters.verbosity,
                                parameters.require_initial_checkpoint,
                                block_info, std::move(start));
      }
  }();
  if constexpr(polynomial)
    if(warm_start != nullptr)
      {
        set_start(solver, *warm_start);
        solver.cold_start = false;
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

  if(reason == SDP_Solver_Terminate_Reason::SIGTERM_Received
     || !parameters.no_final_checkpoint)
    {
      Scoped_Timer save_timer(timers, "save_checkpoint");
      if constexpr(!polynomial)
        solver.save_checkpoint(parameters.solver.checkpoint_out, block_info,
                               parameters.verbosity, parameters_tree);
      else
        solver.save_checkpoint(parameters.solver.checkpoint_out,
                               parameters.verbosity, parameters_tree);
    }

  auto solution = make_solution(solver, sdp, block_info, reason);
  {
    Scoped_Timer save_timer(timers, "save_solution");
    const auto runtime
      = std::chrono::duration_cast<std::chrono::seconds>(
          std::chrono::high_resolution_clock::now() - start_time)
          .count();
    if constexpr(polynomial)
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
          SDPB_PRINT_WARNING("Cannot write profiling data: ", e.what());
        }
    }

  return solution;
}
}
