#pragma once

#include "compute_feasible_and_termination.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"

#include <optional>

namespace Sdpb
{
// A residue is a sum of terms that cancel, e.g. d = c - Tr(A Y) - B y. When its
// errors are only rounding errors is decided here and in step/refine_point.cxx,
// with these words:
//
// - scale: the sum of the magnitudes of the terms. What counts as a term can
//   differ, see max_dual_scale() and dual_scales().
// - relative rounding error: of a sum of products at this precision, relative
//   to the scale.
// - bound: scale * relative rounding error, what rounding can leave in d.
// - excess: how far |d| is above its bound.

// An error below this part of its scale can't be reduced
BigFloat relative_rounding_error(size_t precision);
// Is a point also feasible if its errors are above the thresholds, but only
// rounding errors? Not for a pure feasibility problem, nor at 1024 bits or more,
// where rounding errors are far below any reasonable threshold.
bool rounding_errors_count_as_zero(size_t precision, bool has_objective);

// Is the error below the threshold in units of the problem's own numbers, the
// largest of which is largest_entry? Units above 1 are not used.
bool is_small_relative_to(const BigFloat &error, const BigFloat &threshold,
                          const BigFloat &largest_entry);
// y.p, x.d and Tr(P Y) are the changes of the objectives due to the residues.
// Each must be small: in the duality gap they can cancel.
bool are_objective_changes_small(const BigFloat &max_change,
                                 const BigFloat &y_dot_p,
                                 const BigFloat &x_dot_d,
                                 const BigFloat &P_dot_Y);

// The scales of b - B^T x: |b| + |B|^T |x|, summed over processes. Collective.
Matrix primal_equation_scales(const SDP &sdp, const Block_Vector &x);

// Scales for sum A_p x_p - X and c - Tr(A Y) - B y, computed by terms.
BigFloat max_primal_matrix_scale(const Block_Info &block_info, const SDP &sdp,
                                 const Block_Vector &x,
                                 const Paired_Block_Diagonal_Matrix &X);
Block_Vector
dual_scales(const Block_Info &block_info, const SDP &sdp, const Matrix &y,
            const Paired_Block_Diagonal_Matrix &Y);

// Would a point near the current one be primal or dual feasible if it had these
// errors? Collective
Feasibility feasibility_with_errors(const Residue_Errors &errors,
                                    const Solver_Parameters &parameters,
                                    const Block_Info &block_info,
                                    const SDP &sdp, const SDP_Solver &solver,
                                    const Paired_Block_Diagonal_Matrix &A_Y);

// Is the current point optimal? It has to be primal and dual feasible.
// primal_residue_p is the local part of b - B^T x. Collective
bool is_optimal(const Solver_Parameters &parameters,
                const Block_Info &block_info, const SDP &sdp,
                const SDP_Solver &solver, const Matrix &primal_residue_p,
                const Paired_Block_Diagonal_Matrix &A_Y);

// Before refining a reduced step, allow either sign of the objective gap.
// At the refined point primal_can_be_lower is the actual comparison of the
// primal objective with the dual one. Collective.
Jumps find_jumps(const Solver_Parameters &parameters, const SDP &sdp,
                 const BigFloat &primal_step_length,
                 const BigFloat &dual_step_length,
                 const Residue_Errors &expected_errors,
                 const bool primal_can_be_lower);

struct Termination
{
  Feasibility feasible;
  // Empty if the solver goes on
  std::optional<SDP_Solver_Terminate_Reason> reason;
};
// Does the solve end at the current point, and why? The functions above and
// compute_feasible_and_termination() decide. If they report that the point is
// feasible or optimal, then the solver's residues and errors are computed again
// by terms, which is more accurate, and the decision is repeated. If the solver
// goes on, then it uses these residues. Collective.
Termination
check_termination(const Solver_Parameters &parameters,
                  const Block_Info &block_info, const SDP &sdp,
                  SDP_Solver &solver, const Matrix &primal_residue_p,
                  const Paired_Block_Diagonal_Matrix &A_Y,
                  const BigFloat &primal_step_length,
                  const BigFloat &dual_step_length, int iteration,
                  const Solver_Runtime &runtime, Timers &timers);
}
