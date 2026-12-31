#include "compute_feasible_and_termination.hxx"

#include <array>

namespace Sdpb
{
void compute_feasible_and_termination(
  const Solver_Parameters &parameters, const Feasibility &feasible,
  const bool is_optimal, const Jumps &jumps,
  const BigFloat &primal_step_length, const BigFloat &dual_step_length,
  const int &iteration, const Solver_Runtime &runtime,
  SDP_Solver_Terminate_Reason &terminate_reason, bool &terminate_now)
{
  terminate_now = true;
  if(is_optimal)
    {
      terminate_reason = SDP_Solver_Terminate_Reason::PrimalDualOptimal;
    }
  else if(feasible.dual && parameters.find_dual_feasible)
    {
      terminate_reason = SDP_Solver_Terminate_Reason::DualFeasible;
    }
  else if(feasible.primal && parameters.find_primal_feasible)
    {
      terminate_reason = SDP_Solver_Terminate_Reason::PrimalFeasible;
    }
  else if(jumps.dual)
    {
      terminate_reason = SDP_Solver_Terminate_Reason::DualFeasibleJumpDetected;
    }
  else if(jumps.primal)
    {
      terminate_reason
        = SDP_Solver_Terminate_Reason::PrimalFeasibleJumpDetected;
    }
  else if(iteration > parameters.max_iterations)
    {
      terminate_reason = SDP_Solver_Terminate_Reason::MaxIterationsExceeded;
    }
  else if(!runtime.has_time_for_iteration(parameters.max_runtime))
    {
      terminate_reason = SDP_Solver_Terminate_Reason::MaxRuntimeExceeded;
    }
  else if(iteration > 1 && primal_step_length < parameters.min_primal_step)
    {
      terminate_reason = SDP_Solver_Terminate_Reason::PrimalStepTooSmall;
    }
  else if(iteration > 1 && dual_step_length < parameters.min_dual_step)
    {
      terminate_reason = SDP_Solver_Terminate_Reason::DualStepTooSmall;
    }
  else
    {
      terminate_now = false;
    }
  // Time varies between cores, so follow the decision of the root. The other
  // processes may have found another reason, so take the reason as well.
  std::array<int, 2> decision
    = {terminate_now, static_cast<int>(terminate_reason)};
  mpi::Broadcast(decision.data(), decision.size(), 0, mpi::COMM_WORLD);
  terminate_now = decision[0];
  terminate_reason = static_cast<SDP_Solver_Terminate_Reason>(decision[1]);
}
}
