#include "remove_errors_where_solve_ends.hxx"
#include "is_gap_closed.hxx"
#include "iterative_refinement.hxx"
#include "../optimality.hxx"

namespace Sdpb
{
namespace
{
// The point after a step with a jump. The solve ends there in the next
// iteration, so only the side that jumped is refined, and this as far as
// possible: it is the solution that is written.
[[nodiscard]] std::optional<Precision_Failure>
refine_jump(const Point_Refinement &refinement, const Jumps &jumps,
            const BigFloat &primal_step_length, Primal_Point &new_primal,
            Dual_Point &new_dual)
{
  const auto &parameters = refinement.parameters;
  const BigFloat &reduction = parameters.step_length_reduction;
  // With both jumps, the solve ends with the dual one
  if(jumps.dual)
    {
      if(!refinement.refine_dual(new_dual, reduction))
        return Precision_Failure(Precision_Failure_Reason::dual_jump);
      return std::nullopt;
    }
  // Without an objective, a primal jump can come after a step that isn't full
  const BigFloat max_fraction_to_boundary
    = primal_step_length == BigFloat(1)
        ? reduction
        : max_fraction_after_partial_step(parameters);
  if(!refinement.refine_primal(new_primal, max_fraction_to_boundary))
    return Precision_Failure(Precision_Failure_Reason::primal_jump);
  return std::nullopt;
}

// The point after a step without a jump. Refine the sides that the solve would
// end with if they had no errors. If the errors can't be removed, the solve
// goes on.
void refine_last_point(const Point_Refinement &refinement,
                       const Residue_Errors &new_expected_errors,
                       const Paired_Block_Diagonal_Matrix &A_Y,
                       Primal_Point &new_primal, Dual_Point &new_dual)
{
  const auto &parameters = refinement.parameters;
  const auto &solver = refinement.solver;
  const bool is_optimal
    = is_gap_closed(parameters, solver, new_primal.X, new_dual.Y);
  if(!is_optimal && !parameters.find_primal_feasible
     && !parameters.find_dual_feasible)
    return;
  const auto without_rounding = feasibility_with_errors(
    new_expected_errors, parameters, refinement.block_info, refinement.sdp,
    solver, A_Y);
  const bool is_end
    = is_optimal && without_rounding.primal && without_rounding.dual;

  const BigFloat max_fraction_to_boundary
    = max_fraction_after_partial_step(parameters);
  if(is_end || (parameters.find_dual_feasible && without_rounding.dual))
    refinement.refine_dual(new_dual, max_fraction_to_boundary);
  if(is_end || (parameters.find_primal_feasible && without_rounding.primal))
    refinement.refine_primal(new_primal, max_fraction_to_boundary);
}
}

std::variant<Jumps, Precision_Failure> remove_errors_where_solve_ends(
  const Point_Refinement &refinement, const BigFloat &primal_step_length,
  const BigFloat &dual_step_length, const Residue_Errors &new_expected_errors,
  const bool has_all_bits, const Paired_Block_Diagonal_Matrix &A_Y,
  Primal_Point &new_primal, Dual_Point &new_dual)
{
  const auto &parameters = refinement.parameters;
  const auto &sdp = refinement.sdp;
  const auto jumps_if = [&](const bool primal_is_lower) {
    return find_jumps(parameters, sdp, primal_step_length, dual_step_length,
                      new_expected_errors, primal_is_lower);
  };
  const auto is_primal_lower
    = [&] { return dotu(sdp.primal_objective_c, new_primal.x) < BigFloat(0); };

  // The sign of c.x matters if b = 0. Then adding B y to c changes c.x by
  // y.(B^T x), which is zero at a primal solution. But here x has the errors
  // of the step, and with fewer bits they can dominate c.x. So any sign may be
  // a jump until they are removed.
  Jumps jumps = jumps_if(!has_all_bits || is_primal_lower());
  if(jumps.primal || jumps.dual)
    {
      if(const auto failure = refine_jump(
           refinement, jumps, primal_step_length, new_primal, new_dual))
        return *failure;
      jumps = jumps_if(is_primal_lower());
      // If c = 0, a dual point proves the primal infeasible only for b.y > 0.
      // Check the refined point, without the common objective constant.
      if(jumps.dual && sdp.primal_objective_c.max_abs() == BigFloat(0)
         && Dotu(sdp.dual_objective_b, new_dual.y) <= BigFloat(0))
        {
          jumps.dual = false;
          if(jumps.primal)
            if(const auto failure = refine_jump(
                 refinement, jumps, primal_step_length, new_primal, new_dual))
              return *failure;
        }
    }

  // Also if the jump was only a possible one: the dual side can still end the
  // solve
  if(!jumps.primal && !jumps.dual
     && parameters.search_direction_precision
          == Search_Direction_Precision::reduced)
    refine_last_point(refinement, new_expected_errors, A_Y, new_primal,
                      new_dual);
  return jumps;
}
}
