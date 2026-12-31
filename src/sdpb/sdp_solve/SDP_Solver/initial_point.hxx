#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"

namespace Sdpb
{
// A vanishing first step from a cold start signals the initial scale
// problem. A warm start can legitimately be close to a boundary.
inline bool is_initial_point_off_scale(bool cold_start, size_t iteration,
                                       const BigFloat &primal_step,
                                       const BigFloat &dual_step)
{
  return cold_start && iteration == 1
         && Min(primal_step, dual_step) < BigFloat("1e-30");
}

inline void warn_about_initial_scale()
{
  if(mpi::Rank() == 0)
    SDPB_PRINT_WARNING(
      "First step below 1e-30 from a cold start. Check "
      "initialMatrixScalePrimal and initialMatrixScaleDual. The step "
      "lengths do not identify which scale is off.");
}
}
