#pragma once

#include "sdpb/sdp_solve/SDP_Solver_Terminate_Reason.hxx"
#include "sdpb/sdp_solve/Solver_Parameters.hxx"

#include <El.hpp>
#include <chrono>

namespace Sdpb
{
void compute_feasible_and_termination(
  const Solver_Parameters &parameters, const El::BigFloat &primal_error,
  const El::BigFloat &dual_error, const El::BigFloat &primal_objective,
  const El::BigFloat &dual_objective, const El::BigFloat &duality_gap,
  const bool has_primal_objective, const bool has_dual_objective,
  const El::BigFloat &primal_step_length, const El::BigFloat &dual_step_length,
  const int &iteration,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &solver_start_time,
  bool &is_primal_and_dual_feasible,
  SDP_Solver_Terminate_Reason &terminate_reason, bool &terminate_now);
}
