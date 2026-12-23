#include "solve.hxx"

#include "SDP_Path_Input.hxx"
#include "SDP_Source_Input.hxx"
#include "time_and_solve.hxx"
#include "sdpb/sdpb_util/check_precision.hxx"

namespace Sdpb
{
Solution solve(const Environment &env, const SDP_Source &source,
               const SDPB_Parameters &parameters)
{
  check_precision(parameters.solver.precision);
  const SDP_Source_Input input(source);
  return time_and_solve(env, input, parameters);
}

Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters)
{
  check_precision(parameters.solver.precision);
  const SDP_Path_Input<SDP_Solver, Solution> input{sdp_path};
  return time_and_solve(env, input, parameters);
}

namespace Sdpa
{
Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters)
{
  check_precision(parameters.solver.precision);
  const SDP_Path_Input<SDP_Solver, Solution> input{sdp_path};
  return time_and_solve(env, input, parameters);
}
}
}
