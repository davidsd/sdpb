#pragma once

#include <ostream>
#include <string>

namespace Sdpb
{
// Reasons for terminating the solver.  See the manual for a detailed
// description of each.

enum class SDP_Solver_Terminate_Reason
{
  PrimalDualOptimal,
  PrimalFeasible,
  DualFeasible,
  PrimalFeasibleJumpDetected,
  DualFeasibleJumpDetected,
  MaxComplementarityExceeded,
  MaxIterationsExceeded,
  MaxRuntimeExceeded,
  PrimalStepTooSmall,
  DualStepTooSmall,
  SIGTERM_Received,
  HigherPrecisionNeeded,
  InitialPointOffScale,
};

// Every regular end but SIGTERM has exit code 0, with an answer or without.
// The reason is in out.txt and out.json.
struct Solve_Status
{
  int exit_code;
  bool answered;
};

Solve_Status solve_status(SDP_Solver_Terminate_Reason reason);

std::ostream &
operator<<(std::ostream &os, const SDP_Solver_Terminate_Reason &r);
// The enumerator's name, e.g. "PrimalDualOptimal" (out.json)
std::string terminate_reason_name(const SDP_Solver_Terminate_Reason &r);
}
