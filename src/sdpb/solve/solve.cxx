#include "solve.hxx"

#include "SDP_Path_Input.hxx"
#include "SDP_Source_Input.hxx"
#include "limit_resources.hxx"
#include "solve_once.hxx"
#include "sdpb/sdpb_util/check_precision.hxx"

#include <boost/io/ios_state.hpp>

#include <chrono>
#include <iostream>

namespace Sdpb
{
namespace
{
template <class TInput>
typename TInput::Solution
solve_input(const Environment &env, const TInput &input,
            const SDPB_Parameters &parameters,
            const typename TInput::Solution *warm_start)
{
  // The solver's messages change the format of numbers in std::cout
  const boost::io::ios_base_all_saver cout_format(std::cout);
  const auto start_time = std::chrono::high_resolution_clock::now();
  check_precision(parameters.solver.precision);
  SDPB_ASSERT(warm_start == nullptr || parameters.solver.checkpoint_in.empty(),
              "Both warm_start and solver.checkpoint_in=",
              parameters.solver.checkpoint_in, " are given: choose one");
  SDPB_ASSERT(warm_start == nullptr || !parameters.require_initial_checkpoint,
              "require_initial_checkpoint has no checkpoint: the solve starts "
              "from warm_start");
  const auto thread_limit = limit_resources(env, parameters);
  auto solution = solve_once(env, input, parameters, warm_start, start_time);
  // The program may need the memory for something else
  release_unused_matrix_memory();
  return solution;
}
}

Solution solve(const Environment &env, const SDP_Source &source,
               const SDPB_Parameters &parameters, const Solution *warm_start)
{
  prepare_out_directory(parameters.out_directory);
  const SDP_Source_Input input(source);
  return solve_input(env, input, parameters, warm_start);
}

Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters, const Solution *warm_start)
{
  prepare_out_directory(parameters.out_directory);
  const SDP_Path_Input input{sdp_path};
  return solve_input(env, input, parameters, warm_start);
}

namespace Sdpa
{
// sdp_path is an SDPA file.
Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters, const Solution *warm_start)
{
  prepare_out_directory(parameters.out_directory);
  const SDP_Path_Input input{sdp_path};
  return solve_input(env, input, parameters, warm_start);
}
}
}
