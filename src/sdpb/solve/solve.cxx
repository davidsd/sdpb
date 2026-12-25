#include "solve.hxx"

#include "SDP_Path_Input.hxx"
#include "SDP_Source_Input.hxx"
#include "time_and_solve.hxx"
#include "sdpb/sdpb_util/check_precision.hxx"

#include <boost/io/ios_state.hpp>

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
  check_precision(parameters.solver.precision);
  return warm_start != nullptr
           ? solve_from(env, input, parameters, *warm_start)
           : time_and_solve(env, input, parameters);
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
  const SDP_Path_Input<SDP_Solver, Solution> input{sdp_path};
  return solve_input(env, input, parameters, warm_start);
}

namespace Sdpa
{
Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters, const Solution *warm_start)
{
  prepare_out_directory(parameters.out_directory);
  const SDP_Path_Input<SDP_Solver, Solution> input{sdp_path};
  return solve_input(env, input, parameters, warm_start);
}
}
}
