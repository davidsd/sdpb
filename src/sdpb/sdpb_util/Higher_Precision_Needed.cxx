#include "Higher_Precision_Needed.hxx"
#include "assert.hxx"

namespace Sdpb
{
std::string to_string(const Precision_Failure_Reason reason)
{
  switch(reason)
    {
    case Precision_Failure_Reason::cholesky_X: return "cholesky_X";
    case Precision_Failure_Reason::cholesky_Y: return "cholesky_Y";
    case Precision_Failure_Reason::cholesky_schur: return "cholesky_schur";
    case Precision_Failure_Reason::cholesky_Q: return "cholesky_Q";
    case Precision_Failure_Reason::primal_jump: return "primal_jump";
    case Precision_Failure_Reason::dual_jump: return "dual_jump";
    case Precision_Failure_Reason::search_direction: return "search_direction";
    }
  // No default case, so that the compiler warns about a missing enumerator
  SDPB_RUNTIME_ERROR("Unknown Precision_Failure_Reason=",
                     static_cast<int>(reason));
}
}
