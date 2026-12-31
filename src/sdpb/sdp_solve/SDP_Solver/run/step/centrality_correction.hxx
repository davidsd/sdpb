#pragma once

#include "sdpb/matrix/centrality_correction.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Abstract_Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/SDP_Solver/Jumps.hxx"
#include "sdpb/sdp_solve/Solver_Parameters.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <atomic>
#include <optional>

namespace Sdpb
{
// No if both steps are full, or if the solve ends after them.
// jumps: those after the steps
inline bool
is_correction_useful(const Solver_Parameters &parameters, const Jumps &jumps,
                     const BigFloat &primal_step_length,
                     const BigFloat &dual_step_length)
{
  const bool is_primal_full = primal_step_length == BigFloat(1),
             is_dual_full = dual_step_length == BigFloat(1);
  return !(is_primal_full && is_dual_full) && !jumps.primal && !jumps.dual
         && !(is_primal_full && parameters.find_primal_feasible)
         && !(is_dual_full && parameters.find_dual_feasible);
}

// The matrix's centrality_correction() for all blocks together, for a step
// twice as long as the present one, or full. None if no block needs one.
//
// Why a correction: the step length is set by the eigenvalues of X Y that
// reach zero first, and these are the ones far from the others. The direction
// (dX, dY) comes from a linear approximation that leaves some of them outlying,
// so the steps stay short. One more solve, with the decompositions of S and Q
// that are there already, brings them back. With it, a step length reduction of
// 0.9 works for nearly all problems; without it, 0.9 is too large for more of
// them. It is no guarantee: in rare cases the steps still become ten times
// shorter in each iteration, where 0.7 finds the solution.
//
// A full step is meant to bring the eigenvalues to beta mu, a step alpha to
// (1 - alpha) mu + alpha beta mu, and they are compared with that. It matters
// far from the solution: from a bad starting point, steps can be shorter than
// 1e-10 and beta larger than 1e10. Compared with beta mu, all eigenvalues
// would be outlying there, and the correction would spoil the direction. So it
// becomes small together with the step.
//
// The change of the direction is found from a linear approximation too. Where
// that is poor, the corrected direction can allow a shorter step than the one
// before. Then step() keeps the one before.
//
// Collective.
template <class Derived>
std::optional<Derived>
centrality_correction(const Block_Diagonal_Cholesky &X_cholesky,
                      const Block_Diagonal_Cholesky &Y_cholesky,
                      const Abstract_Block_Diagonal_Matrix<Derived> &dX,
                      const Abstract_Block_Diagonal_Matrix<Derived> &dY,
                      const BigFloat &beta, const BigFloat &mu,
                      const BigFloat &primal_step_length,
                      const BigFloat &dual_step_length, Timers &timers)
{
  Scoped_Timer timer(timers, "centralityCorrection");
  const auto longer = [](const BigFloat &step_length) {
    return Min(step_length * BigFloat(2), BigFloat(1));
  };
  const BigFloat longer_primal = longer(primal_step_length),
                 longer_dual = longer(dual_step_length),
                 alpha = Min(longer_primal, longer_dual),
                 target_mu = (1 - alpha) * mu + alpha * beta * mu;
  // A full step with a centering parameter of zero has no center to aim at
  if(target_mu <= BigFloat(0))
    return std::nullopt;
  Derived result(static_cast<const Derived &>(dX));
  std::atomic<int> is_changed = 0;
  parallel_for(dX.blocks.size(), [&](const size_t b) {
    auto correction = centrality_correction(
      X_cholesky.blocks[b], Y_cholesky.blocks[b], dX.blocks[b], dY.blocks[b],
      target_mu, longer_primal, longer_dual);
    if(correction)
      {
        result.blocks[b] = std::move(*correction);
        is_changed = 1;
      }
    else
      Zero(result.blocks[b]);
  });
  if(!mpi::AllReduce(int(is_changed), mpi::MAX, mpi::COMM_WORLD))
    return std::nullopt;
  return result;
}
}
