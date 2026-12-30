#include "optimality.hxx"
#include "compute_residues_and_errors.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"

#include <functional>

namespace Sdpb
{
namespace
{
// Rounding errors of a residue, in units of the last place of its largest
// terms. Generous, since errors of many operations add up. It doesn't grow with
// the number of terms: terms that are zero would make the test weaker.
constexpr int num_rounding_units = 1000;
// From this precision on, rounding errors are far below any threshold in use,
// and the thresholds are taken as they are
constexpr size_t min_precision_without_rounding_errors = 1024;
// A Rounding_Scale is computed again if it was reused so many times...
constexpr int max_reuses_of_rounding_scale = 10;
// ...or if the error is within this factor of the old rounding error
constexpr int rounding_scale_safety_factor = 100;
}

bool rounding_errors_count_as_zero(const size_t precision,
                                   const bool has_objective)
{
  return has_objective && precision < min_precision_without_rounding_errors;
}

BigFloat relative_rounding_error(const size_t precision)
{
  // Numbers have a whole number of 64-bit words
  const size_t bits = 64 * ((precision + 63) / 64);
  BigFloat result(num_rounding_units);
  result.gmp_float >>= bits;
  return result;
}

bool is_small_relative_to(const BigFloat &error, const BigFloat &threshold,
                          const BigFloat &largest_entry)
{
  const BigFloat unit = largest_entry == BigFloat(0)
                          ? BigFloat(1)
                          : Min(largest_entry, BigFloat(1));
  return error < threshold * unit;
}

bool are_objective_changes_small(const BigFloat &max_change,
                                 const BigFloat &y_dot_p,
                                 const BigFloat &x_dot_d,
                                 const BigFloat &P_dot_Y)
{
  return Abs(y_dot_p) < max_change && Abs(x_dot_d) < max_change
         && Abs(P_dot_Y) < max_change;
}

Matrix primal_equation_scales(const SDP &sdp, const Block_Vector &x)
{
  const auto N = sdp.dual_objective_b.Height();
  std::vector<Matrix> terms(x.blocks.size());
  parallel_for(terms.size(), [&](const size_t index) {
    terms[index] = Matrix(N, 1);
    Zero(terms[index]);
    sdp.free_var_matrix.blocks.at(index).add_absolute_product(
      Orientation::TRANSPOSE, x.blocks[index], terms[index]);
  });
  Matrix result = Sum(terms, N);
  AllReduce(result, mpi::COMM_WORLD);
  Matrix abs_b(sdp.dual_objective_b);
  EntrywiseAbs(abs_b);
  result += abs_b;
  return result;
}

// max(|X| + sum_p |A_p| |x_p|), with the same factor 1/2 for pairs as in P.
BigFloat max_primal_matrix_scale(const Block_Info &block_info, const SDP &sdp,
                                 const Block_Vector &x,
                                 const Paired_Block_Diagonal_Matrix &X)
{
  auto abs_bases = sdp.bilinear_bases;
  Block_Vector abs_x(x);
  // compute_primal_residues_by_terms() subtracts X. The minus sign makes it
  // add |X|.
  Paired_Block_Diagonal_Matrix minus_abs_X(X),
    result(block_info.psd_matrix_block_sizes(), block_info.block_indices);
  parallel_for(abs_bases.size(), [&](const size_t index) {
    EntrywiseAbs(abs_bases[index]);
    EntrywiseAbs(minus_abs_X.blocks[index]);
    minus_abs_X.blocks[index] *= BigFloat(-1);
  });
  parallel_for(abs_x.blocks.size(),
               [&](const size_t index) { EntrywiseAbs(abs_x.blocks[index]); });
  compute_primal_residues_by_terms(block_info, abs_bases, abs_x, minus_abs_X,
                                   result);
  return result.max_abs();
}

namespace
{
// Replace each entry of a positive semidefinite matrix by minus its largest
// possible magnitude, |Y_ij| <= sqrt(Y_ii Y_jj), or minus its magnitude if
// rounding errors violate this.
void set_to_minus_max_magnitudes(Matrix &Y)
{
  std::vector<BigFloat> roots(Y.Height());
  for(int64_t row = 0; row < Y.Height(); ++row)
    roots[row] = Sqrt(Abs(Y.Get(row, row)));
  for(int64_t column = 0; column < Y.Width(); ++column)
    for(int64_t row = 0; row < Y.Height(); ++row)
      Y.Set(row, column,
            -Max(Abs(Y.Get(row, column)), roots[row] * roots[column]));
}
}

// The scales of compute_dual_residues_by_terms(), one for each equation:
// |c| + |B| |y| + |v|^T |Y| |v|. They are larger than those of max_dual_scale()
// with |Tr(A Y)|, since the terms of the trace can cancel.
Block_Vector
dual_scales(const Block_Info &block_info, const SDP &sdp, const Matrix &y,
            const Paired_Block_Diagonal_Matrix &Y)
{
  Block_Vector result(sdp.primal_objective_c);
  auto abs_bases = sdp.bilinear_bases;
  // subtract_traces_by_terms() subtracts Y. The minus sign makes it add |Y|.
  auto minus_abs_Y = Y;
  parallel_for(abs_bases.size(), [&](const size_t index) {
    EntrywiseAbs(abs_bases[index]);
    set_to_minus_max_magnitudes(minus_abs_Y.blocks[index]);
  });
  parallel_for(result.blocks.size(), [&](const size_t index) {
    EntrywiseAbs(result.blocks[index]);
    sdp.free_var_matrix.blocks.at(index).add_absolute_product(
      Orientation::NORMAL, y, result.blocks[index]);
  });
  subtract_traces_by_terms(block_info, abs_bases, minus_abs_Y, result);
  return result;
}

namespace
{
// The largest scale of c - Tr(A Y) - B y, |c| + |B| |y| + sum_parity |Tr(A Y)|.
// The traces count as one term each, since A_Y is given. dual_scales() above
// is larger.
BigFloat
max_dual_scale(const Block_Info &block_info, const SDP &sdp, const Matrix &y,
               const Paired_Block_Diagonal_Matrix &A_Y)
{
  Block_Vector sums(sdp.primal_objective_c);
  parallel_for(sums.blocks.size(), [&](const size_t index) {
    auto &sum = sums.blocks[index];
    EntrywiseAbs(sum);
    sdp.free_var_matrix.blocks.at(index).add_absolute_product(
      Orientation::NORMAL, y, sum);
    const size_t block_index = block_info.block_indices[index];
    const size_t num_points = block_info.num_points[block_index];
    parallel_for_each_pair(
      block_info.dimensions[block_index],
      [&](const size_t row, const size_t column) {
        auto sum_sub_block = get_subvector(sum, row, column, num_points);
        for(const size_t parity : {0, 1})
          {
            auto diagonal = GetDiagonal(get_submatrix(
              A_Y.get_block(index, parity), column, row, num_points));
            EntrywiseAbs(diagonal);
            Axpy(1, diagonal, sum_sub_block);
          }
      });
  });
  return sums.max_abs();
}

// Compute the Rounding_Scales at the current point. Each function is
// collective and costs a pass over all blocks: call them only when needed.
struct Rounding_Scale_Functions
{
  std::function<BigFloat()> P, p, dual;
};

Rounding_Scale_Functions
rounding_scale_functions(const Block_Info &block_info, const SDP &sdp,
                         const SDP_Solver &solver,
                         const Paired_Block_Diagonal_Matrix &A_Y)
{
  return {[&] {
            return max_primal_matrix_scale(block_info, sdp, solver.x,
                                           solver.X);
          },
          [&] {
            const Matrix scales = primal_equation_scales(sdp, solver.x);
            return MaxAbs(scales);
          },
          [&] { return max_dual_scale(block_info, sdp, solver.y, A_Y); }};
}

bool has_objective(const SDP &sdp)
{
  return MaxAbs(sdp.dual_objective_b) > BigFloat(0);
}

// The part of its scale that an error may have if it is above the threshold.
// Zero if only the thresholds count
BigFloat
allowed_relative_error(const Solver_Parameters &parameters, const SDP &sdp)
{
  if(!rounding_errors_count_as_zero(parameters.precision, has_objective(sdp)))
    return 0;
  return relative_rounding_error(parameters.precision);
}

// Is the error below the threshold, or below relative_error times the scale of
// its terms, i.e. a rounding error? Computes the scale if it is needed, and
// keeps it in `scale`.
bool check_threshold(const BigFloat &error, const BigFloat &threshold,
                     const BigFloat &relative_error, Rounding_Scale &scale,
                     const std::function<BigFloat()> &compute_scale)
{
  if(error < threshold)
    return true;
  if(relative_error == BigFloat(0))
    return false;
  // An old scale can postpone the computation of a new one, but it never
  // makes an error pass.
  if(!scale.value.has_value()
     || scale.num_reuses >= max_reuses_of_rounding_scale
     || error < rounding_scale_safety_factor * relative_error
                  * scale.value.value())
    {
      scale.value = compute_scale();
      scale.num_reuses = 0;
    }
  else
    {
      ++scale.num_reuses;
    }
  return error < relative_error * scale.value.value();
}

// If the numbers of the problem are tiny, then a point can have errors below
// the thresholds, equal objectives, and be far from the optimum.
// So each error must also be small in units of the problem's own numbers.
bool are_errors_small_relative_to_problem(
  const Solver_Parameters &parameters, const SDP &sdp,
  const SDP_Solver &solver, const BigFloat &relative_error,
  const Rounding_Scale_Functions &compute_rounding_scales)
{
  const auto is_small = [&](const BigFloat &error, const BigFloat &threshold,
                            const BigFloat &largest_entry,
                            const std::function<BigFloat()> &compute_scale) {
    if(is_small_relative_to(error, threshold, largest_entry))
      return true;
    return relative_error > BigFloat(0)
           && error < relative_error * compute_scale();
  };
  return is_small(solver.primal_error_p, parameters.primal_error_threshold,
                  MaxAbs(sdp.dual_objective_b), compute_rounding_scales.p)
         && is_small(solver.primal_error_P, parameters.primal_error_threshold,
                     solver.X.max_abs(), compute_rounding_scales.P)
         && is_small(solver.dual_error, parameters.dual_error_threshold,
                     sdp.primal_objective_c.max_abs(),
                     compute_rounding_scales.dual);
}

// A small residue can change an objective if its multiplier is large.
bool are_objectives_accurate(const Solver_Parameters &parameters,
                             const SDP_Solver &solver,
                             const Matrix &primal_residue_p)
{
  const BigFloat max_change
    = parameters.duality_gap_threshold
      * Max(Abs(solver.primal_objective) + Abs(solver.dual_objective),
            BigFloat(1));
  const auto y_dot_p = mpi::AllReduce(Dotu(solver.y, primal_residue_p),
                                      mpi::SUM, mpi::COMM_WORLD);
  const auto x_dot_d = dotu(solver.x, solver.dual_residues);
  const auto P_dot_Y
    = frobenius_product_symmetric(solver.primal_residues, solver.Y);
  return are_objective_changes_small(max_change, y_dot_p, x_dot_d, P_dot_Y);
}
}

Feasibility feasibility_with_errors(const Residue_Errors &errors,
                                    const Solver_Parameters &parameters,
                                    const Block_Info &block_info,
                                    const SDP &sdp, const SDP_Solver &solver,
                                    const Paired_Block_Diagonal_Matrix &A_Y)
{
  const BigFloat relative_error = allowed_relative_error(parameters, sdp);
  const auto compute_rounding_scales
    = rounding_scale_functions(block_info, sdp, solver, A_Y);
  Feasibility result;
  result.primal
    = check_threshold(errors.P, parameters.primal_error_threshold,
                      relative_error, solver.rounding_scales.P,
                      compute_rounding_scales.P)
      && check_threshold(errors.p, parameters.primal_error_threshold,
                         relative_error, solver.rounding_scales.p,
                         compute_rounding_scales.p);
  result.dual = check_threshold(errors.dual, parameters.dual_error_threshold,
                                relative_error, solver.rounding_scales.dual,
                                compute_rounding_scales.dual);
  return result;
}

bool is_optimal(const Solver_Parameters &parameters,
                const Block_Info &block_info, const SDP &sdp,
                const SDP_Solver &solver, const Matrix &primal_residue_p,
                const Paired_Block_Diagonal_Matrix &A_Y)
{
  return solver.duality_gap < parameters.duality_gap_threshold
         && (!has_objective(sdp)
             || (are_errors_small_relative_to_problem(
                   parameters, sdp, solver,
                   allowed_relative_error(parameters, sdp),
                   rounding_scale_functions(block_info, sdp, solver, A_Y))
                 && are_objectives_accurate(parameters, solver,
                                            primal_residue_p)));
}

Jumps find_jumps(const Solver_Parameters &parameters, const SDP &sdp,
                 const BigFloat &primal_step_length,
                 const BigFloat &dual_step_length,
                 const Residue_Errors &expected_errors,
                 const bool primal_can_be_lower)
{
  Jumps result;
  result.dual
    = parameters.detect_dual_feasible_jump && dual_step_length == BigFloat(1);
  // Zero since the first full step. The errors themselves can stay above
  // --primalErrorThreshold: they are rounding errors, and those don't count as
  // zero without an objective
  const bool do_primal_equations_hold
    = expected_errors.P == BigFloat(0) && expected_errors.p == BigFloat(0);
  if(parameters.detect_primal_feasible_jump && do_primal_equations_hold)
    {
      result.primal = has_objective(sdp) ? primal_step_length == BigFloat(1)
                                         : primal_can_be_lower;
    }
  return result;
}

Termination
check_termination(const Solver_Parameters &parameters,
                  const Block_Info &block_info, const SDP &sdp,
                  SDP_Solver &solver, const Matrix &primal_residue_p,
                  const Paired_Block_Diagonal_Matrix &A_Y,
                  const BigFloat &primal_step_length,
                  const BigFloat &dual_step_length, const int iteration,
                  const Solver_Runtime &runtime, Timers &timers)
{
  const auto check = [&] {
    const Feasibility feasible = feasibility_with_errors(
      {solver.primal_error_P, solver.primal_error_p, solver.dual_error},
      parameters, block_info, sdp, solver, A_Y);
    const bool optimal = feasible.primal && feasible.dual
                         && is_optimal(parameters, block_info, sdp, solver,
                                       primal_residue_p, A_Y);
    bool terminate_now;
    SDP_Solver_Terminate_Reason terminate_reason{};
    compute_feasible_and_termination(
      parameters, feasible, optimal, solver.jumps, primal_step_length,
      dual_step_length, iteration, runtime, terminate_reason, terminate_now);
    return Termination{feasible, terminate_now
                                   ? std::optional(terminate_reason)
                                   : std::nullopt};
  };
  const Termination termination = check();
  if(termination.reason && solve_status(*termination.reason).answered)
    {
      compute_residues_and_errors_by_terms(
        block_info, sdp, solver.x, solver.X, solver.y, solver.Y,
        solver.primal_residues, solver.primal_error_P, solver.dual_residues,
        solver.dual_error, timers);
      return check();
    }
  return termination;
}
}
