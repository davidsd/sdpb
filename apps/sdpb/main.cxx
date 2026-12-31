//=======================================================================
// Copyright 2014-2015 David Simmons-Duffin.
// Distributed under the MIT License.
// (See accompanying file LICENSE or copy at
//  http://opensource.org/licenses/MIT)
//=======================================================================

#include "sdpb/solve/run_program.hxx"
#include "sdpb/solve/solve.hxx"

using namespace Sdpb;

namespace
{
int solve_sdp(const Environment &env, const SDPB_App_Parameters &p)
{
  const auto terminate_reason
    = p.is_sdpa()
        ? Sdpa::solve(env, p.sdp_path, p.parameters).terminate_reason
        : solve(env, p.sdp_path, p.parameters).terminate_reason;
  if(terminate_reason == SDP_Solver_Terminate_Reason::SIGTERM_Received
     && mpi::Rank() == 0)
    Output("Received SIGTERM, exiting gracefully...");
  return solve_status(terminate_reason).exit_code;
}
}

int main(int argc, char **argv)
{
  return run_program(argc, argv, {"SDPB", {}}, solve_sdp);
}
