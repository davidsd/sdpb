#include "SDP_Solver_Terminate_Reason.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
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
    default: SDPB_RUNTIME_ERROR("Unknown SDP_Solver_Terminate_Reason=", r);
    }
  return os;
}

std::string terminate_reason_name(const SDP_Solver_Terminate_Reason &r)
{
  switch(r)
    {
    case SDP_Solver_Terminate_Reason::PrimalDualOptimal:
      return "PrimalDualOptimal";
    case SDP_Solver_Terminate_Reason::PrimalFeasible: return "PrimalFeasible";
    case SDP_Solver_Terminate_Reason::DualFeasible: return "DualFeasible";
    case SDP_Solver_Terminate_Reason::PrimalFeasibleJumpDetected:
      return "PrimalFeasibleJumpDetected";
    case SDP_Solver_Terminate_Reason::DualFeasibleJumpDetected:
      return "DualFeasibleJumpDetected";
    case SDP_Solver_Terminate_Reason::MaxIterationsExceeded:
      return "MaxIterationsExceeded";
    case SDP_Solver_Terminate_Reason::MaxRuntimeExceeded:
      return "MaxRuntimeExceeded";
    case SDP_Solver_Terminate_Reason::MaxComplementarityExceeded:
      return "MaxComplementarityExceeded";
    case SDP_Solver_Terminate_Reason::PrimalStepTooSmall:
      return "PrimalStepTooSmall";
    case SDP_Solver_Terminate_Reason::DualStepTooSmall:
      return "DualStepTooSmall";
    case SDP_Solver_Terminate_Reason::SIGTERM_Received:
      return "SIGTERM_Received";
    }
  // No default case, so that the compiler warns about a missing enumerator
  SDPB_RUNTIME_ERROR("Unknown SDP_Solver_Terminate_Reason=",
                     static_cast<int>(r));
}
}
