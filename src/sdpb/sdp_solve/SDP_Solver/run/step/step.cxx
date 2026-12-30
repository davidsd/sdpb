#include "compute_search_direction/compute_search_direction.hxx"
#include "initialize_schur_complement_solver/initialize_schur_complement_solver.hxx"
#include "centering_parameters.hxx"
#include "centrality_correction.hxx"
#include "compute_R_error.hxx"
#include "step_length.hxx"
#include "remove_errors_where_solve_ends.hxx"
#include "update_cond_numbers.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/optimality.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"

#include <tuple>

namespace Sdpb
{
std::optional<Precision_Failure> SDP_Solver::step(
  const Environment &env, const Solver_Parameters &parameters,
  const Verbosity &verbosity, const std::size_t &total_psd_rows,
  const bool &step_as_feasible, const std::optional<Factor_Accuracy> &accuracy,
  const Block_Info &block_info, const SDP &sdp,
  const Block_Diagonal_Cholesky &X_cholesky,
  const Block_Diagonal_Cholesky &Y_cholesky,
  const Paired_Block_Diagonal_Matrix &A_X_inv,
  const Paired_Block_Diagonal_Matrix &A_Y, const Matrix &primal_residue_p,
  Q_Cholesky &Q, BigFloat &mu, BigFloat &beta_corrector,
  BigFloat &primal_step_length, BigFloat &dual_step_length,
  bool &terminate_now, Timers &timers, BigFloat &Q_cond_number,
  BigFloat &max_block_cond_number, std::string &max_block_cond_number_name)
{
  Scoped_Timer step_timer(timers, "step");

  BigFloat beta_predictor;

  // SchurComplementCholesky = L', the Cholesky decomposition of the
  // Schur complement matrix S.
  Schur_Complement_Cholesky schur_complement_cholesky;

  // SchurOffDiagonal = L'^{-1} FreeVarMatrix, needed in solving the
  // Schur complement equation.
  Block_Matrix schur_off_diagonal;

  // Compute SchurComplement and prepare to solve the Schur
  // complement equation for dx, dy
  if(const auto failure = initialize_schur_complement_solver(
       env, block_info, sdp, A_X_inv, A_Y, accuracy, schur_complement_cholesky,
       inverse_precision, schur_off_diagonal, Q, timers, verbosity))
    return failure;
  if(parameters.search_direction_precision
     == Search_Direction_Precision::reduced)
    direction_accuracy.record_lost_bits(Q);
  const auto record_cancellation = [&](const BigFloat &size_squared) {
    direction_accuracy.record_cancellation(size_squared, mu * total_psd_rows);
  };

  // Search direction: These quantities have the same structure
  // as (x, X, y, Y). They are computed twice each iteration:
  // once in the predictor step, and once in the corrector step.
  const auto X_sizes = block_info.psd_matrix_block_sizes();
  const auto &block_indices = block_info.block_indices;
  Block_Vector dx;
  Matrix dy;
  Paired_Block_Diagonal_Matrix dX(X_sizes, block_indices),
    dY(X_sizes, block_indices);
  if(verbosity >= Verbosity::trace)
    {
      print_allocation_message_per_node(env, "dX", get_allocated_bytes(dX));
      print_allocation_message_per_node(env, "dY", get_allocated_bytes(dY));
    }

  {
    // Calculate matrix products -XY and PrimalResidues Y.
    // -XY will be reused for mu, R-err, compute_search_direction().
    // PrimalResidues Y will be reused for compute_search_direction().
    Scoped_Timer XY_timer(timers, "XY");
    Paired_Block_Diagonal_Matrix minus_XY(X_sizes, block_indices),
      PY(X_sizes, block_indices);
    if(verbosity >= Verbosity::trace)
      {
        print_allocation_message_per_node(env, "XY",
                                          get_allocated_bytes(minus_XY));
        print_allocation_message_per_node(env, "PY", get_allocated_bytes(PY));
      }
    scale_multiply_add(BigFloat(-1), X, Y, BigFloat(0), minus_XY);
    multiply(primal_residues, Y, PY);
    XY_timer.stop();

    // Compute the complementarity mu = Tr(X Y)/X.dim
    {
      Scoped_Timer mu_timer(timers, "mu");
      mu = -minus_XY.trace() / total_psd_rows;
    }
    if(mu > parameters.max_complementarity)
      {
        terminate_now = true;
        return std::nullopt;
      }

    // R = mu * I - XY
    // R_error = maxAbs(R)
    R_error = compute_R_error(mu, minus_XY, timers);

    {
      Scoped_Timer predictor_timer(timers,
                                   "computeSearchDirection(betaPredictor)");

      // Compute the predictor solution for (dx, dX, dy, dY)
      beta_predictor
        = predictor_centering_parameter(parameters, step_as_feasible);
      record_cancellation(compute_search_direction(
        block_info, sdp, *this, minus_XY, PY, schur_complement_cholesky,
        schur_off_diagonal, X_cholesky, beta_predictor, mu, primal_residue_p,
        false, Q, dx, dX, dy, dY));
    }

    // Compute the corrector solution for (dx, dX, dy, dY)
    {
      Scoped_Timer corrector_timer(timers,
                                   "computeSearchDirection(betaCorrector)");
      beta_corrector = corrector_centering_parameter(
        parameters, X, dX, Y, dY, mu, step_as_feasible, total_psd_rows);

      record_cancellation(compute_search_direction(
        block_info, sdp, *this, minus_XY, PY, schur_complement_cholesky,
        schur_off_diagonal, X_cholesky, beta_corrector, mu, primal_residue_p,
        true, Q, dx, dX, dy, dY));
    }

    // Calculate condition numbers for Cholesky matrices
    update_cond_numbers(Q, block_info, schur_complement_cholesky, X_cholesky,
                        Y_cholesky, timers, Q_cond_number,
                        max_block_cond_number, max_block_cond_number_name);
  }
  // Compute step-lengths that preserve positive definiteness of X, Y
  const auto step_lengths = [&](const Paired_Block_Diagonal_Matrix &dX,
                                const Paired_Block_Diagonal_Matrix &dY) {
    const BigFloat primal
      = step_length(X_cholesky, X, dX, parameters.step_length_reduction,
                    "stepLength(XCholesky)", timers);
    const BigFloat dual
      = step_length(Y_cholesky, Y, dY, parameters.step_length_reduction,
                    "stepLength(YCholesky)", timers);
    // If our problem is both dual-feasible and primal-feasible,
    // ensure we're following the true Newton direction.
    if(step_as_feasible)
      return std::pair(Min(primal, dual), Min(primal, dual));
    return std::pair(primal, dual);
  };
  std::tie(primal_step_length, dual_step_length) = step_lengths(dX, dY);

  const Jumps jumps_along_direction = find_jumps(
    parameters, sdp, primal_step_length, dual_step_length,
    expected_errors->after_step(primal_step_length, dual_step_length),
    primal_objective + primal_step_length * dotu(sdp.primal_objective_c, dx)
      < sdp.objective_const);
  if(is_correction_useful(parameters, jumps_along_direction,
                          primal_step_length, dual_step_length))
    {
      auto correction = centrality_correction(
        X_cholesky, Y_cholesky, dX, dY, beta_corrector, mu, primal_step_length,
        dual_step_length, timers);
      if(correction)
        {
          Scoped_Timer correct_timer(timers, "correctSearchDirection");
          auto corrected = correct_search_direction(
            block_info, sdp, *this, schur_complement_cholesky,
            schur_off_diagonal, X_cholesky, Q, std::move(*correction), dx, dX,
            dy, dY);
          record_cancellation(corrected.change_squared);
          const auto [primal, dual] = step_lengths(corrected.dX, corrected.dY);
          // The correction is there to make the step longer
          if(primal * dual >= primal_step_length * dual_step_length)
            {
              dx = std::move(corrected.dx);
              dX = std::move(corrected.dX);
              dy = std::move(corrected.dy);
              dY = std::move(corrected.dY);
              primal_step_length = primal;
              dual_step_length = dual;
            }
        }
    }

  // The number of bits rests on estimates. Now measure the accuracy, for the
  // direction to be taken.
  const BigFloat Tr_XY = mu * total_psd_rows;
  const Direction_Error direction_error = compute_direction_error(
    block_info, sdp, *this, schur_complement_cholesky, Q, primal_residue_p, dx,
    dy, dY, timers);
  direction_bits = direction_error.right_bits(Tr_XY);
  print_direction_error(
    direction_error,
    accuracy ? std::optional(direction_accuracy.estimated_bits(*accuracy))
             : std::nullopt,
    Tr_XY, total_psd_rows, primal_step_length, dual_step_length, parameters,
    verbosity);
  if(accuracy
     && !Direction_Accuracy::is_accurate_enough(direction_bits.value()))
    return Precision_Failure(Precision_Failure_Reason::search_direction,
                             std::nullopt,
                             "The search direction has too few right bits.");

  // The new point: (x, X) + primalStepLength*(dx, dX) and
  // (y, Y) + dualStepLength*(dy, dY)
  dx *= primal_step_length;
  dX *= primal_step_length;
  dy *= dual_step_length;
  dY *= dual_step_length;
  dx += x;
  dX += X;
  dy += y;
  dY += Y;
  Primal_Point new_primal{std::move(dx), std::move(dX)};
  Dual_Point new_dual{std::move(dy), std::move(dY)};
  const Residue_Errors new_expected_errors
    = expected_errors->after_step(primal_step_length, dual_step_length);
  const Point_Refinement refinement{parameters,
                                    block_info,
                                    sdp,
                                    *this,
                                    X_cholesky,
                                    Y_cholesky,
                                    schur_complement_cholesky,
                                    schur_off_diagonal,
                                    Q,
                                    timers};
  const auto jumps_or_failure = remove_errors_where_solve_ends(
    refinement, primal_step_length, dual_step_length, new_expected_errors,
    !accuracy, A_Y, new_primal, new_dual);
  if(const auto *failure = std::get_if<Precision_Failure>(&jumps_or_failure))
    return *failure;

  // The iterate changes from here on, so nothing below may fail for lack of
  // precision: the step would be computed again.
  expected_errors = new_expected_errors;
  jumps = std::get<Jumps>(jumps_or_failure);
  x = std::move(new_primal.x);
  X = std::move(new_primal.X);
  y = std::move(new_dual.y);
  Y = std::move(new_dual.Y);
  return std::nullopt;
}
}
