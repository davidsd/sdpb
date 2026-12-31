#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdp_solve/SDP_Solver/Jumps.hxx"
#include "sdpb/sdp_solve/SDP_Solver_Terminate_Reason.hxx"
#include "sdpb/sdp_solve/Solver_Parameters.hxx"

#include "Solver_Runtime.hxx"

namespace Sdpb
{
struct Feasibility
{
  bool primal, dual;
};

// Collective: all processes take the decision and the reason of rank 0.
// terminate_reason is meaningful only if terminate_now.
void compute_feasible_and_termination(
  const Solver_Parameters &parameters, const Feasibility &feasible,
  const bool is_optimal, const Jumps &jumps,
  const BigFloat &primal_step_length, const BigFloat &dual_step_length,
  const int &iteration, const Solver_Runtime &runtime,
  SDP_Solver_Terminate_Reason &terminate_reason, bool &terminate_now);

// SDPA uses the absolute errors and the gap.
inline void compute_feasible_and_termination(
  const Solver_Parameters &parameters, const BigFloat &primal_error,
  const BigFloat &dual_error, const BigFloat &duality_gap, const Jumps &jumps,
  const BigFloat &primal_step_length, const BigFloat &dual_step_length,
  const int &iteration, const Solver_Runtime &runtime,
  bool &is_primal_and_dual_feasible,
  SDP_Solver_Terminate_Reason &terminate_reason, bool &terminate_now)
{
  const bool primal = primal_error < parameters.primal_error_threshold;
  const bool dual = dual_error < parameters.dual_error_threshold;
  const bool is_optimal
    = primal && dual && duality_gap < parameters.duality_gap_threshold;
  is_primal_and_dual_feasible = primal && dual;
  compute_feasible_and_termination(
    parameters, {primal, dual}, is_optimal, jumps, primal_step_length,
    dual_step_length, iteration, runtime, terminate_reason, terminate_now);
}
}
