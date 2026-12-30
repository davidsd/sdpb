#include "solve.hxx"

#include "SDP_Path_Input.hxx"
#include "SDP_Source_Input.hxx"
#include "Loaded_SDP_Data.hxx"
#include "launch.hxx"
#include "solve_once.hxx"
#include "limit_resources.hxx"
#include "sdpb/sdpb_util/check_precision.hxx"
#include "sdpb/sdpb_util/make_directories.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <boost/io/ios_state.hpp>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>
#include <utility>

namespace Sdpb
{
namespace
{
template <class TInput>
typename TInput::Solution
solve_input(const Environment &env, TInput input,
            const SDPB_Parameters &parameters,
            std::optional<typename TInput::Solution> warm_start)
{
  const auto start_time = std::chrono::high_resolution_clock::now();
  // The solver's messages change the format of numbers in std::cout
  const boost::io::ios_base_all_saver cout_format(std::cout);
  const auto thread_limit = limit_resources(env, parameters.solver.max_memory);
  return solve_once(env, input, parameters, std::move(warm_start), start_time);
}

// Rank zero. Reserve the same staging paths that publish the reports.
void prepare_reports(const std::filesystem::path &out)
{
  if(out.empty())
    return;
  make_directories(out);
  for(const auto *name : {"out.txt.tmp", "out.json.tmp"})
    {
      const auto path = out / name;
      const auto status = symlink_status(path);
      SDPB_ASSERT((!exists(status) || is_regular_file(status))
                    && std::ofstream(path, std::ios::app).good(),
                  "Error when writing to: ", path);
    }
}

// Before reading the input, invalidate both previous reports.
// The iterate may still be the only complete start.
void prepare(const Environment &env, const SDPB_Parameters &parameters,
             const bool has_warm_start)
{
  prepare_out_directory(parameters.out_directory);
  check_precision(parameters.solver.precision);
  check_num_threads(env);
  SDPB_ASSERT(!has_warm_start || parameters.solver.checkpoint_in.empty(),
              "Both warm_start and solver.checkpoint_in=",
              parameters.solver.checkpoint_in, " are given: choose one");
  SDPB_ASSERT(!has_warm_start || !parameters.require_initial_checkpoint,
              "require_initial_checkpoint has no checkpoint: the solve starts "
              "from warm_start");
  // Fails now, not at the first checkpoint
  rethrow_on_all_processes("Creating checkpoint directory", [&] {
    const auto &directory = parameters.solver.checkpoint_out;
    if(mpi::Rank() == 0 && !directory.empty())
      make_directories(directory);
  });
  rethrow_on_all_processes("Preparing solver directories", [&] {
    if(mpi::Rank() == 0)
      {
        check_solver_directories(parameters);
        prepare_reports(parameters.out_directory);
        if(!parameters.solver.checkpoint_out.empty())
          restore_interrupted_retry(parameters.solver.checkpoint_out
                                    / "higher_precision");
      }
  });
}
}

Solution
solve(const Environment &env, Loaded_SDP &input,
      const SDPB_Parameters &parameters, std::optional<Solution> warm_start)
{
  prepare(env, parameters, warm_start.has_value());
  auto &data = *input.data;
  SDPB_ASSERT_EQUAL(data.precision, gmp::Precision());
  return solve_input(env,
                     SDP_Reference{data.sdp_path, data.block_info, data.sdp,
                                   data.written_checkpoints},
                     parameters, std::move(warm_start));
}

Solution
solve(const Environment &env, const SDP_Source &source,
      const SDPB_Parameters &parameters, std::optional<Solution> warm_start)
{
  prepare(env, parameters, warm_start.has_value());
  return solve_input(env, SDP_Source_Input(source), parameters,
                     std::move(warm_start));
}

Solution
solve(const Environment &env, const std::filesystem::path &sdp_path,
      const SDPB_Parameters &parameters, std::optional<Solution> warm_start)
{
  prepare(env, parameters, warm_start.has_value());
  return solve_input(env, SDP_Path_Input{sdp_path}, parameters,
                     std::move(warm_start));
}

namespace Sdpa
{
Solution
solve(const Environment &env, const std::filesystem::path &sdp_path,
      const SDPB_Parameters &parameters, std::optional<Solution> warm_start)
{
  prepare(env, parameters, warm_start.has_value());
  return solve_input(env, SDP_Path_Input{sdp_path}, parameters,
                     std::move(warm_start));
}
}
}
