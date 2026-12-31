#pragma once

#include "sdpb/sdpa_solve/SDP_Solver.hxx"

#include <variant>

namespace Sdpb::Sdpa
{
// x and X after a step
struct Primal_Point
{
  Matrix x;
  Block_Diagonal_Matrix X;
};

// The matrices of the current step, for removing the errors of the new point.
// The primal side needs no equations to be solved: every x is allowed, and X is
// computed from it.
struct Point_Refinement
{
  const Solver_Parameters &parameters;
  const Block_Info &block_info;
  const SDP &sdp;
  // The point before the step, and its decompositions
  const SDP_Solver &solver;
  const Block_Diagonal_Cholesky &X_cholesky;
  const Block_Diagonal_Cholesky &Y_cholesky;
  // The Schur complement
  const Q_Cholesky &S;
  Timers &timers;
};

// If the solve ends at the new point, remove the errors that the step left in
// the equations. The result is the jumps at the new point, or a
// Precision_Failure if the step isn't good enough, as in
// sdp_solve/SDP_Solver/run/step/remove_errors_where_solve_ends.hxx.
//
// A new X or Y counts only if it stays well inside the positive matrices.
//
// new_expected_errors: SDP_Solver::expected_errors after the step.
// has_all_bits: was the direction computed with all bits? Collective.
[[nodiscard]] std::variant<Jumps, Precision_Failure>
remove_errors_where_solve_ends(const Point_Refinement &refinement,
                               const BigFloat &primal_step_length,
                               const BigFloat &dual_step_length,
                               const Residue_Errors &new_expected_errors,
                               bool has_all_bits, Primal_Point &new_primal,
                               Block_Diagonal_Matrix &new_Y);
}
