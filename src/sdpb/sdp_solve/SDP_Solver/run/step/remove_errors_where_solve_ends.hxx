#pragma once

#include "refine_point.hxx"

#include <variant>

namespace Sdpb
{
// A step leaves errors of its own in the equations. The next steps make them
// smaller, so they matter only if the solve ends at the new point. Then this
// function removes them. The result is one of
//
// - the jumps at the new point, see find_jumps(). If there is none, the solve
//   can still end there as feasible or optimal, or go on.
// - a Precision_Failure. A large error can make a step full, or change the sign
//   of an objective, where the problem has no feasible point. So a jump whose
//   errors can't be removed doesn't count, and the step isn't good enough.
//
// new_expected_errors: SDP_Solver::expected_errors after the step.
// has_all_bits: was the direction computed with all bits? Collective.
[[nodiscard]] std::variant<Jumps, Precision_Failure>
remove_errors_where_solve_ends(const Point_Refinement &refinement,
                               const BigFloat &primal_step_length,
                               const BigFloat &dual_step_length,
                               const Residue_Errors &new_expected_errors,
                               bool has_all_bits,
                               const Paired_Block_Diagonal_Matrix &A_Y,
                               Primal_Point &new_primal, Dual_Point &new_dual);
}
