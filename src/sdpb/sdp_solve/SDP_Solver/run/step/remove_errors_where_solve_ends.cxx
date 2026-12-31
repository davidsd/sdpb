#include "remove_errors_where_solve_ends.hxx"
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

}

std::variant<Jumps, Precision_Failure> remove_errors_where_solve_ends(
  const Point_Refinement &refinement, const BigFloat &primal_step_length,
  const BigFloat &dual_step_length, const Residue_Errors &new_expected_errors,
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

  Jumps jumps = jumps_if(is_primal_lower());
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

  return jumps;
}
}
