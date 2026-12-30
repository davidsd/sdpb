#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

namespace Sdpb
{
// R = mu * I - XY
// R_error = maxAbs(R)
// Collective.
template <class Derived>
[[nodiscard]] BigFloat
compute_R_error(const BigFloat &mu,
                const Abstract_Block_Diagonal_Matrix<Derived> &minus_XY,
                Timers &timers)
{
  Scoped_Timer R_error_timer(timers, "R_error");
  std::vector<BigFloat> block_errors(minus_XY.blocks.size());
  parallel_for(minus_XY.blocks.size(), [&](const size_t b) {
    Matrix R(minus_XY.blocks[b]);
    ShiftDiagonal(R, mu);
    block_errors[b] = MaxAbs(R);
  });
  BigFloat R_error = 0;
  for(const auto &block_error : block_errors)
    R_error = std::max(R_error, block_error);
  return mpi::AllReduce(R_error, mpi::MAX, mpi::COMM_WORLD);
}
}
