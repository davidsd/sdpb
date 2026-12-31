#pragma once

#include "Direction_Accuracy.hxx"
#include "is_gap_closed.hxx"
#include "sdpb/matrix/Factor_Accuracy.hxx"
#include "sdpb/sdpb_util/BuildString.hxx"
#include "sdpb/sdpb_util/Higher_Precision_Needed.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <optional>

namespace Sdpb
{
// One step of the solver, for both kinds of SDP_Solver: with fewer bits if
// they are enough, otherwise with all bits. If these aren't enough either, it
// throws Higher_Precision_Needed.
//
// step(accuracy) computes a step from the current point. Without a
// Factor_Accuracy it uses all bits. If the bits weren't enough, it returns
// what failed and leaves the point unchanged. Collective.
template <class Solver, class Step>
void step_with_enough_bits(const Solver_Parameters &parameters,
                           const Verbosity verbosity,
                           const bool step_as_feasible, Solver &solver,
                           const Step &step)
{
  // If the errors of the last direction are all that is left between the point
  // and an answer, then removing them has failed. Use all bits.
  const bool try_fewer_bits
    = parameters.search_direction_precision
        == Search_Direction_Precision::reduced
      && !(step_as_feasible
           && is_gap_closed(parameters, solver, solver.X, solver.Y));
  // None without an estimate, as in the first step of a new solve
  const std::optional<Factor_Accuracy> accuracy
    = try_fewer_bits ? solver.direction_accuracy.for_next_step()
                     : std::nullopt;

  std::optional<Precision_Failure> failure = step(accuracy);
  if(failure && accuracy)
    {
      if(verbosity >= Verbosity::debug && mpi::Rank() == 0)
        Output("Compute the step again with full precision: ",
               failure->detail);
      ++solver.repeated_steps.total;
      // A failed factorization or excessive complementarity can end the
      // attempt before measurement. Never count the previous direction.
      solver.direction_bits.reset();
      failure = step(std::nullopt);
      if(solver.direction_bits
         && !Direction_Accuracy::is_accurate_enough(*solver.direction_bits))
        ++solver.repeated_steps.below_minimum;
    }
  if(failure)
    throw Higher_Precision_Needed(*failure);
}
}
