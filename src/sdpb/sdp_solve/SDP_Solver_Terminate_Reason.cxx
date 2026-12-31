#include "SDP_Solver_Terminate_Reason.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <csignal>

namespace Sdpb
{
Solve_Status solve_status(const SDP_Solver_Terminate_Reason reason)
{
  using R = SDP_Solver_Terminate_Reason;
  switch(reason)
    {
    case R::PrimalDualOptimal:
    case R::PrimalFeasible:
    case R::DualFeasible:
    case R::PrimalFeasibleJumpDetected:
    case R::DualFeasibleJumpDetected: return {0, true};
    case R::MaxIterationsExceeded:
    case R::MaxRuntimeExceeded:
    case R::MaxComplementarityExceeded:
    case R::PrimalStepTooSmall:
    case R::DualStepTooSmall:
    case R::InitialPointOffScale:
    case R::HigherPrecisionNeeded: return {0, false};
    case R::SIGTERM_Received: return {SIGTERM, false};
    }
  SDPB_RUNTIME_ERROR("Unknown termination reason ", static_cast<int>(reason));
}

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
    case SDP_Solver_Terminate_Reason::HigherPrecisionNeeded:
      os << "higher precision needed";
      break;
    case SDP_Solver_Terminate_Reason::InitialPointOffScale:
      os << "initial point off-scale for this SDP";
      break;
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
    case SDP_Solver_Terminate_Reason::HigherPrecisionNeeded:
      return "HigherPrecisionNeeded";
    case SDP_Solver_Terminate_Reason::InitialPointOffScale:
      return "InitialPointOffScale";
    case SDP_Solver_Terminate_Reason::SIGTERM_Received:
      return "SIGTERM_Received";
    }
  // No default case, so that the compiler warns about a missing enumerator
  SDPB_RUNTIME_ERROR("Unknown SDP_Solver_Terminate_Reason=",
                     static_cast<int>(r));
}
}
