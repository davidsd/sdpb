#pragma once

#include <ostream>

// Reasons for terminating the solver.  See the manual for a detailed
// description of each.

enum class SDP_Solver_Terminate_Reason
{
  PrimalDualOptimal,
  PrimalFeasible,
  DualFeasible,
  PrimalFeasibleJumpDetected,
  DualFeasibleJumpDetected,
  DualObjectiveStop,
  PrimalObjectiveStop,
  MaxComplementarityExceeded,
  MaxIterationsExceeded,
  MaxRuntimeExceeded,
  PrimalStepTooSmall,
  DualStepTooSmall,
  SIGTERM_Received,
  PrecisionFallback,
};

std::ostream &
operator<<(std::ostream &os, const SDP_Solver_Terminate_Reason &r);
