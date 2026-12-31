#include "refine_point.hxx"
#include "../compute_residues_and_objectives.hxx"
#include "../constraint_matrix_weighted_sum.hxx"
#include "../find_jumps.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/is_gap_closed.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/iterative_refinement.hxx"

namespace Sdpb::Sdpa
{
namespace
{
// The dual residue is r = c - F^*(new_Y). For S u = r, adding
// Sym(X^-1 F(u) Y) removes it, since its traces are S u. Use the old
// X, Y and factorization, and measure the new residue with all bits.
// Return the residue that is left.
Matrix remove_dual_residues(const Point_Refinement &refinement,
                            Block_Diagonal_Matrix &new_Y)
{
  const auto &sdp = refinement.sdp;
  const auto &Y = refinement.solver.Y;
  const auto residues = [&](const Block_Diagonal_Matrix &point) {
    Matrix r;
    BigFloat error;
    compute_dual_residues_and_error(sdp, point, r, error, refinement.timers);
    return r;
  };
  const auto refine = [&](const Block_Diagonal_Matrix &point, Matrix r) {
    // r is replicated. S.solve adds its right-hand sides.
    if(mpi::Rank() != 0)
      Zero(r);
    const auto u = refinement.S.solve(r);
    Block_Diagonal_Matrix F(Y), correction(Y);
    constraint_matrix_weighted_sum(sdp, u, F);
    multiply(F, Y, correction);
    cholesky_solve(refinement.X_cholesky, correction);
    correction.symmetrize();
    correction += point;
    return correction;
  };
  return refine_while_improving(
    new_Y, residues, refine, [](const Matrix &r, bool) { return MaxAbs(r); });
}

// After a full step, a large equation may not admit the absolute
// threshold even at working precision. Bound the rounding of each
// trace separately. Include both triangles, the process sums and c.
bool are_below_threshold_or_rounding_errors(const Matrix &dual_residues,
                                            const Point_Refinement &refinement,
                                            const Block_Diagonal_Matrix &new_Y)
{
  const auto &threshold = refinement.parameters.dual_error_threshold;
  if(MaxAbs(dual_residues) < threshold)
    return true;

  const auto &sdp = refinement.sdp;
  auto bounds = sdp.local_trace_magnitudes(new_Y);
  AllReduce(bounds, mpi::COMM_WORLD);
  for(int64_t i = 0; i < bounds.Height(); ++i)
    bounds.Set(i, 0, bounds.Get(i, 0) + Abs(sdp.primal_objective_c.Get(i, 0)));
  size_t terms = mpi::Size(mpi::COMM_WORLD) + 1;
  for(const size_t n : refinement.block_info.block_dimensions)
    terms += n * n;
  bounds
    *= max_relative_rounding_error(refinement.parameters.precision, terms);
  return max_excess_over_rounding_bounds(dual_residues, bounds, threshold)
         == BigFloat(0);
}

// The point after a step without a dual jump. If the solve would end there
// without errors, remove them from Y. If they can't be removed, Y stays as it
// was and the solve goes on.
void refine_last_point(const Point_Refinement &refinement,
                       const Residue_Errors &new_expected_errors,
                       const Block_Diagonal_Matrix &new_X,
                       Block_Diagonal_Matrix &new_Y)
{
  const auto &parameters = refinement.parameters;
  const auto &solver = refinement.solver;
  const bool is_primal_feasible
    = new_expected_errors.P < parameters.primal_error_threshold;
  const bool is_dual_feasible
    = new_expected_errors.dual < parameters.dual_error_threshold;
  const bool is_end
    = is_dual_feasible
      && (parameters.find_dual_feasible
          || (is_primal_feasible
              && is_gap_closed(parameters, solver, new_X, new_Y)));
  if(!is_end)
    return;

  Scoped_Timer timer(refinement.timers, "refineDual");
  auto refined = new_Y;
  const auto residues = remove_dual_residues(refinement, refined);
  if(MaxAbs(residues) < parameters.dual_error_threshold
     && stays_inside(refinement.Y_cholesky, solver.Y, refined,
                     max_fraction_after_partial_step(parameters)))
    new_Y = std::move(refined);
}
}

std::variant<Jumps, Precision_Failure> remove_errors_where_solve_ends(
  const Point_Refinement &refinement, const BigFloat &primal_step_length,
  const BigFloat &dual_step_length, const Residue_Errors &new_expected_errors,
  const bool has_all_bits, Primal_Point &new_primal,
  Block_Diagonal_Matrix &new_Y)
{
  const auto &parameters = refinement.parameters;
  const auto &sdp = refinement.sdp;
  const auto jumps_if = [&](const bool primal_is_lower) {
    return find_jumps(parameters, sdp, primal_step_length, dual_step_length,
                      new_expected_errors, primal_is_lower);
  };
  const auto is_primal_lower = [&] {
    return Dotu(sdp.primal_objective_c, new_primal.x)
           < dotu(sdp.sdp_block_F_0, new_Y);
  };

  const auto &solver = refinement.solver;
  const auto max_fraction_to_boundary = [&](const BigFloat &step_length) {
    return step_length == BigFloat(1)
             ? parameters.step_length_reduction
             : max_fraction_after_partial_step(parameters);
  };

  // Dual takes precedence. Its correction can reverse the objective
  // comparison. With fewer bits either sign is possible before refinement.
  Jumps jumps = jumps_if(!has_all_bits || is_primal_lower());
  const bool is_dual_refined = jumps.dual;
  if(jumps.dual)
    {
      Scoped_Timer timer(refinement.timers, "refineDual");
      auto refined = new_Y;
      const auto residues = remove_dual_residues(refinement, refined);
      if(!are_below_threshold_or_rounding_errors(residues, refinement, refined)
         || !stays_inside(refinement.Y_cholesky, solver.Y, refined,
                          max_fraction_to_boundary(dual_step_length)))
        return Precision_Failure(Precision_Failure_Reason::dual_jump);
      new_Y = std::move(refined);
      jumps = jumps_if(is_primal_lower());
      if(jumps.dual)
        return Jumps{false, true};
    }
  if(jumps.primal)
    {
      // No primal solve is needed. Use exactly the X given by x.
      constraint_matrix_weighted_sum(sdp, new_primal.x, new_primal.X);
      new_primal.X -= sdp.sdp_block_F_0;
      if(!stays_inside(refinement.X_cholesky, solver.X, new_primal.X,
                       max_fraction_to_boundary(primal_step_length)))
        return Precision_Failure(Precision_Failure_Reason::primal_jump);
      // Even a possible jump needs the positivity check before a reduced
      // direction is accepted. Only then apply the actual sign test.
      if(!has_all_bits && !is_dual_refined)
        jumps = jumps_if(is_primal_lower());
    }
  // Unlike in the ordinary solver, also after a primal jump: it changes only x
  // and X, and the solve can still end as dual feasible or optimal, which come
  // before a jump.
  if(!is_dual_refined
     && parameters.search_direction_precision
          == Search_Direction_Precision::reduced)
    refine_last_point(refinement, new_expected_errors, new_primal.X, new_Y);
  return jumps;
}
}
