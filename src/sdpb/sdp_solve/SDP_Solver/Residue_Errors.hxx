#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"

namespace Sdpb
{
// The largest entries of the residues P, p and d (SDP_Solver)
struct Residue_Errors
{
  BigFloat P, p, dual;

  // With exact solves the equations lose this fraction of their residues.
  [[nodiscard]] Residue_Errors
  after_step(const BigFloat &primal_step, const BigFloat &dual_step) const
  {
    return {P * (1 - primal_step), p * (1 - primal_step),
            dual * (1 - dual_step)};
  }
};
}
