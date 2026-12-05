#include "SDP_Solver_Terminate_Reason.hxx"
#include "sdpb_util/assert.hxx"

std::ostream &
operator<<(std::ostream &os, const SDP_Solver_Terminate_Reason &r)
{
  switch(r)
    {
    case SDP_Solver_Terminate_Reason::PrimalDualOptimal:
      os << "found primal-dual optimal solution";
      break;
    case SDP_Solver_Terminate_Reason::PrimalFeasible:
      os << "found primal feasible solution";
      break;
    case SDP_Solver_Terminate_Reason::DualFeasible:
      os << "found dual feasible solution";
      break;
    case SDP_Solver_Terminate_Reason::PrimalFeasibleJumpDetected:
      os << "primal feasible jump detected";
      break;
    case SDP_Solver_Terminate_Reason::DualFeasibleJumpDetected:
      os << "dual feasible jump detected";
      break;
    case SDP_Solver_Terminate_Reason::DualObjectiveStop:
      os << "dual feasible with dualObjective above dualObjectiveStop";
      break;
    case SDP_Solver_Terminate_Reason::PrimalObjectiveStop:
      os << "primal feasible with primalObjective below primalObjectiveStop";
      break;
    case SDP_Solver_Terminate_Reason::MaxIterationsExceeded:
      os << "maxIterations exceeded";
      break;
    case SDP_Solver_Terminate_Reason::MaxRuntimeExceeded:
      os << "maxRuntime exceeded";
      break;
    case SDP_Solver_Terminate_Reason::MaxComplementarityExceeded:
      os << "maxComplementarity exceeded";
      break;
    case SDP_Solver_Terminate_Reason::PrimalStepTooSmall:
      os << "primal step too small";
      break;
    case SDP_Solver_Terminate_Reason::DualStepTooSmall:
      os << "dual step too small";
      break;
    case SDP_Solver_Terminate_Reason::SIGTERM_Received:
      os << "SIGTERM signal received";
      break;
    case SDP_Solver_Terminate_Reason::PrecisionFallback:
      os << "precision fallback requested";
      break;
    default: RUNTIME_ERROR("Unknown SDP_Solver_Terminate_Reason=", r);
    }
  return os;
}
