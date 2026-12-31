#include "compute_S.hxx"
#include "compute_search_direction.hxx"
#include "refine_point.hxx"
#include "update_cond_numbers.hxx"
#include "sdpb/matrix/Not_Positive_Definite.hxx"
#include "../find_jumps.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/centering_parameters.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/centrality_correction.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/compute_R_error.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/step_length.hxx"
#include "sdpb/sdpa_solve/memory_estimates.hxx"

#include <tuple>

namespace Sdpb::Sdpa
{
std::optional<Precision_Failure> SDP_Solver::step(
  const Environment &env, const Solver_Parameters &parameters,
  const Verbosity &verbosity, size_t total_psd_rows, bool step_as_feasible,
  const std::optional<Factor_Accuracy> &accuracy, const Block_Info &block_info,
  const SDP &sdp, const Block_Diagonal_Cholesky &X_cholesky,
  const Block_Diagonal_Cholesky &Y_cholesky, const S_Method &s_method,
  Q_Cholesky &S, BigFloat &mu, BigFloat &beta_corrector,
  BigFloat &primal_step_length, BigFloat &dual_step_length,
  bool &terminate_now, Timers &timers, BigFloat &S_cond_number,
  BigFloat &max_block_cond_number, std::string &max_block_cond_number_name)
{
  Scoped_Timer step_timer(timers, "step");

  // Search direction: These quantities have the same structure
  // as (x, X, y, Y). They are computed twice each iteration:
  // once in the predictor step, and once in the corrector step.
  Matrix dx(x.Height(), 1);
  Block_Diagonal_Matrix dX(X), dY(Y);
  if(verbosity >= Verbosity::trace)
    {
      print_allocation_message_per_node(env, "dx", get_allocated_bytes(dx));
      print_allocation_message_per_node(env, "dX", get_allocated_bytes(dX));
      print_allocation_message_per_node(env, "dY", get_allocated_bytes(dY));
    }
  std::optional<Schur_Precision> bits;
  if(accuracy)
    bits = Schur_Precision{accuracy->Q_bits(),
                           accuracy->Q_bits() + bits_lost_in_traces};
  const auto record_cancellation = [&](const BigFloat &Lt_dx_squared) {
    direction_accuracy.record_cancellation(Lt_dx_squared, mu * total_psd_rows);
  };
  {
    // S_ij = Tr(G_i^T G_j), where
    // G_i = L_x_inv F_i L_Y
    // L_X, L_Y are Cholesky decomposition matrices for X and Y, respectively
    // S is an (m x m) matrix.
    std::optional<Block_Sharers> sharers;
    if(block_info.shared_block.has_value())
      sharers.emplace(Block_Sharers{block_info.shared_block->processes->value,
                                    sdp.shared_block_F});
    try
      {
        const auto local_bits_lost
          = compute_S(sdp.sdp_blocks_F, sharers, X, Y, X_cholesky, Y_cholesky,
                      s_method, S, timers, bits);
        if(parameters.search_direction_precision
           == Search_Direction_Precision::reduced)
          bits_lost_in_traces
            = mpi::AllReduce(local_bits_lost, mpi::MAX, mpi::COMM_WORLD);
        Scoped_Timer Cholesky_timer(timers, "Cholesky_S");
        S.cholesky();
      }
    catch(const Not_Positive_Definite &)
      {
        // S uses the Q factorization, hence cholesky_Q
        return Precision_Failure(
          Precision_Failure_Reason::cholesky_Q, std::nullopt,
          "S is not positive definite at this precision. The constraints may "
          "be linearly dependent.");
      }

    if(parameters.search_direction_precision
       == Search_Direction_Precision::reduced)
      {
        direction_accuracy.record_lost_bits(S);
        // Compare the bits of S with what its traces and its factorization
        // lost. compute_direction_error() can't replace this: it measures the
        // error in the norm of S, so it hides one of S itself. The main solver
        // checks the factors of its blocks of S directly, but nothing else
        // checks this S.
        if(bits)
          {
            // If S has fewer bits than it was asked for, these are the most
            // that Q_Cholesky has. Then the step again wouldn't help.
            const bool enough_for_factor
              = S.num_bits() < bits->factor_bits
                || direction_accuracy.has_enough_bits(S.num_bits());
            const bool enough_for_traces = direction_accuracy.has_enough_bits(
              bits->trace_bits - bits_lost_in_traces);
            if(!enough_for_factor || !enough_for_traces)
              return Precision_Failure(Precision_Failure_Reason::cholesky_Q,
                                       std::nullopt,
                                       "Too many bits of S are lost.");
          }
      }

    // Calculate matrix products -XY and PY, where P = primal_residues.
    // They will be reused for mu, R-err, compute_search_direction().
    Scoped_Timer XY_timer(timers, "XY");
    Block_Diagonal_Matrix minus_XY(X), PY(X);
    if(verbosity >= Verbosity::trace)
      {
        print_allocation_message_per_node(env, "XY",
                                          get_allocated_bytes(minus_XY));
        print_allocation_message_per_node(env, "PY", get_allocated_bytes(PY));
      }
    multiply(primal_residues, Y, PY);
    scale_multiply_add(BigFloat(-1), X, Y, BigFloat(0), minus_XY);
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

      // Compute the predictor solution for (dx, dX, dY)
      const auto beta_predictor
        = predictor_centering_parameter(parameters, step_as_feasible);
      record_cancellation(compute_search_direction(sdp, *this, minus_XY, PY,
                                                   X_cholesky, beta_predictor,
                                                   mu, false, S, dx, dX, dY));
    }

    // Compute the corrector solution for (dx, dX, dY)
    {
      Scoped_Timer corrector_timer(timers,
                                   "computeSearchDirection(betaCorrector)");
      beta_corrector = corrector_centering_parameter(
        parameters, X, dX, Y, dY, mu, step_as_feasible, total_psd_rows);

      record_cancellation(compute_search_direction(sdp, *this, minus_XY, PY,
                                                   X_cholesky, beta_corrector,
                                                   mu, true, S, dx, dX, dY));
    }

    // Calculate condition numbers for Cholesky matrices
    update_cond_numbers(S, block_info, X_cholesky, Y_cholesky, timers,
                        S_cond_number, max_block_cond_number,
                        max_block_cond_number_name);
  }
  // Step lengths that preserve positive definiteness of X, Y.
  // Also from a feasible point, each side takes its own length, as in SDPA: x
  // and X occur only in the primal residues, Y only in the dual ones, so the
  // point stays feasible. The shorter length for both would take more
  // iterations.
  const auto step_lengths
    = [&](const Block_Diagonal_Matrix &dX, const Block_Diagonal_Matrix &dY) {
        return std::pair(
          step_length(X_cholesky, X, dX, parameters.step_length_reduction,
                      "stepLength(XCholesky)", timers),
          step_length(Y_cholesky, Y, dY, parameters.step_length_reduction,
                      "stepLength(YCholesky)", timers));
      };
  std::tie(primal_step_length, dual_step_length) = step_lengths(dX, dY);

  const Jumps jumps_along_direction = find_jumps(
    parameters, sdp, primal_step_length, dual_step_length,
    expected_errors->after_step(primal_step_length, dual_step_length),
    primal_objective + primal_step_length * Dotu(sdp.primal_objective_c, dx)
      < dual_objective + dual_step_length * dotu(sdp.sdp_block_F_0, dY));
  if(is_correction_useful(parameters, jumps_along_direction,
                          primal_step_length, dual_step_length))
    {
      const auto correction = centrality_correction(
        X_cholesky, Y_cholesky, dX, dY, beta_corrector, mu, primal_step_length,
        dual_step_length, timers);
      if(correction)
        {
          Scoped_Timer correct_timer(timers, "correctSearchDirection");
          auto corrected = correct_search_direction(sdp, *this, X_cholesky, S,
                                                    *correction, dx, dX, dY);
          record_cancellation(corrected.Lt_ddx_squared);
          const auto [primal, dual] = step_lengths(corrected.dX, corrected.dY);
          // The correction is there to make the step longer
          if(primal * dual >= primal_step_length * dual_step_length)
            {
              dx = std::move(corrected.dx);
              dX = std::move(corrected.dX);
              dY = std::move(corrected.dY);
              primal_step_length = primal;
              dual_step_length = dual;
            }
        }
    }

  // The number of bits rests on estimates. Now measure the accuracy, for the
  // direction to be taken.
  const BigFloat Tr_XY = mu * total_psd_rows;
  const Direction_Error direction_error
    = compute_direction_error(sdp, *this, S, dY, timers);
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

  // Form the point to be kept. A retry must still see the old one.
  Primal_Point new_primal{x, std::move(dX)};
  Axpy(primal_step_length, dx, new_primal.x);
  new_primal.X *= primal_step_length;
  dY *= dual_step_length;
  new_primal.X += X;
  dY += Y;
  auto new_Y = std::move(dY);
  const Residue_Errors new_expected_errors
    = expected_errors->after_step(primal_step_length, dual_step_length);
  const Point_Refinement refinement{parameters, block_info, sdp, *this,
                                    X_cholesky, Y_cholesky, S,   timers};
  const auto jumps_or_failure = remove_errors_where_solve_ends(
    refinement, primal_step_length, dual_step_length, new_expected_errors,
    !accuracy, new_primal, new_Y);
  if(const auto *failure = std::get_if<Precision_Failure>(&jumps_or_failure))
    return *failure;

  // The iterate changes from here on, so nothing below may fail for lack of
  // precision: the step would be computed again.
  expected_errors = new_expected_errors;
  jumps = std::get<Jumps>(jumps_or_failure);
  x = std::move(new_primal.x);
  X = std::move(new_primal.X);
  Y = std::move(new_Y);
  return std::nullopt;
}
}
