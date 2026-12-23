#include "solve.hxx"

#include "SDP_Path_Input.hxx"
#include "time_and_solve.hxx"

namespace Sdpb
{
Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters)
{
  const SDP_Path_Input<SDP_Solver, Solution> input{sdp_path};
  return time_and_solve(env, input, parameters);
}

namespace Sdpa
{
Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters)
{
  const SDP_Path_Input<SDP_Solver, Solution> input{sdp_path};
  return time_and_solve(env, input, parameters);
}
}
}
