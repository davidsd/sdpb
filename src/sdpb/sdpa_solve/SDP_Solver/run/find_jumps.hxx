#pragma once

#include "sdpb/sdp_solve/SDP_Solver/run/compute_feasible_and_termination.hxx"
#include "sdpb/sdp_solve/SDP_Solver/Residue_Errors.hxx"
#include "sdpb/sdpa_solve/SDP.hxx"

namespace Sdpb::Sdpa
{
// Allow either sign of the objective gap before refining a reduced step.
// At the refined point primal_can_be_lower is the actual comparison.
// In SDPA's format each side can be without an objective:
// the primal one if c = 0, the dual one if F_0 = 0.
// expected_errors: SDP_Solver's, after the step. Collective
inline Jumps find_jumps(const Solver_Parameters &parameters, const SDP &sdp,
                        const BigFloat &primal_step_length,
                        const BigFloat &dual_step_length,
                        const Residue_Errors &expected_errors,
                        const bool primal_can_be_lower)
{
  // The errors are zero since the first full step
  const bool do_primal_equations_hold = expected_errors.P == BigFloat(0);
  const bool do_dual_equations_hold = expected_errors.dual == BigFloat(0);
  Jumps result;
  if(parameters.detect_primal_feasible_jump && do_primal_equations_hold)
    {
      const bool has_dual_objective
        = sdp.sdp_block_F_0.max_abs() > BigFloat(0);
      result.primal = has_dual_objective ? primal_step_length == BigFloat(1)
                                         : primal_can_be_lower;
    }
  if(parameters.detect_dual_feasible_jump && do_dual_equations_hold)
    {
      const bool has_primal_objective
        = MaxAbs(sdp.primal_objective_c) > BigFloat(0);
      result.dual = has_primal_objective ? dual_step_length == BigFloat(1)
                                         : primal_can_be_lower;
    }
  return result;
}
}
