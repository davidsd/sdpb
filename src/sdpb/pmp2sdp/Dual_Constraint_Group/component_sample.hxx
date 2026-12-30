#pragma once

#include "sdpb/pmp2sdp/Dual_Constraint_Group.hxx"

namespace Sdpb
{
// The program's own polynomial n of a pair at sample point k. Without a
// normalization c is component 0, and column n - 1 of B is minus component n.
inline BigFloat
component_sample(const Dual_Constraint_Group &group, const size_t pair,
                 const size_t n, const size_t k)
{
  if(n == 0)
    return group.constraint_constants.at(pair * group.num_points + k);
  const auto *samples = group.constraint_matrix.segment(pair, n - 1);
  return samples == nullptr ? BigFloat(0) : -samples[k];
}
}
