#pragma once

#include "sdpb/sdp_solve/SDP_Solver/run/step/max_block_cholesky_condition_number.hxx"
#include "sdpb/sdpa_solve/SDP_Solver.hxx"

namespace Sdpb::Sdpa
{
// Collective. Report S separately from the worst block of X and Y.
inline void
update_cond_numbers(const Q_Cholesky &S, const Block_Info &block_info,
                    const Block_Diagonal_Cholesky &X_cholesky,
                    const Block_Diagonal_Cholesky &Y_cholesky, Timers &timers,
                    // Output variables:
                    BigFloat &S_cond_number, BigFloat &max_block_cond_number,
                    std::string &max_block_cond_number_name)
{
  Scoped_Timer cond_number_timer(timers, "condition_numbers");

  S_cond_number = S.condition_number();

  max_block_cond_number = 0;
  max_block_cond_number_name = "";

  auto get_block_index = [&](const size_t local_block_index) {
    return block_info.block_indices.at(local_block_index);
  };

  // X_cholesky, Y_cholesky

  auto [X_index, X_cholesky_cond]
    = max_block_cholesky_condition_number(X_cholesky.blocks, get_block_index);
  auto [Y_index, Y_cholesky_cond]
    = max_block_cholesky_condition_number(Y_cholesky.blocks, get_block_index);

  {
    max_block_cond_number = X_cholesky_cond;
    max_block_cond_number_name = BuildString("X_cholesky.block_", X_index);
    if(max_block_cond_number < Y_cholesky_cond)
      {
        max_block_cond_number = Y_cholesky_cond;
        max_block_cond_number_name = BuildString("Y_cholesky.block_", Y_index);
      }
  }
}
}
