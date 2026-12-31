#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"

namespace Sdpb
{
// Multiply the initial X of block b by 2^e_b and its Y by 2^-e_b, which keeps
// X Y. The exponents e_b are SDP::initial_scale_log2, for all blocks. If b = 0,
// nothing sets a scale for x, and the initial X and Y stay as they are.
inline void
apply_initial_scale_log2(const std::vector<int> &exponents,
                         const std::vector<size_t> &indices, const Matrix &b,
                         Paired_Block_Diagonal_Matrix &X,
                         Paired_Block_Diagonal_Matrix &Y)
{
  if(exponents.empty() || MaxAbs(b) == BigFloat(0))
    return;
  for(size_t i = 0; i < indices.size(); ++i)
    {
      const int64_t exponent = exponents.at(indices[i]);
      const auto primal = power_of_2(exponent), dual = power_of_2(-exponent);
      for(size_t parity : {0, 1})
        {
          X.get_block(i, parity) *= primal;
          Y.get_block(i, parity) *= dual;
        }
    }
}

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
