#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdp_solve/SDP_Solver_Terminate_Reason.hxx"
#include "sdpb/sdp_solve/Solver_Parameters.hxx"

#include <chrono>

namespace Sdpb
{
// Collective: all processes take the decision and the reason of rank 0.
// terminate_reason is meaningful only if terminate_now.
void compute_feasible_and_termination(
  const Solver_Parameters &parameters, const BigFloat &primal_error,
  const BigFloat &dual_error, const BigFloat &primal_objective,
  const BigFloat &dual_objective, const BigFloat &duality_gap,
  const bool has_primal_objective, const bool has_dual_objective,
  const BigFloat &primal_step_length, const BigFloat &dual_step_length,
  const int &iteration,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &solver_start_time,
  bool &is_primal_and_dual_feasible,
  SDP_Solver_Terminate_Reason &terminate_reason, bool &terminate_now);
}
