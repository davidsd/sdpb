#include "compute_search_direction/compute_search_direction.hxx"
#include "initialize_schur_complement_solver/initialize_schur_complement_solver.hxx"
#include "centering_parameters.hxx"
#include "compute_R_error.hxx"
#include "step_length.hxx"
#include "update_cond_numbers.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"

namespace Sdpb
{
void SDP_Solver::step(
  const Environment &env, const Solver_Parameters &parameters,
  const Verbosity &verbosity, const std::size_t &total_psd_rows,
  const bool &is_primal_and_dual_feasible, const Block_Info &block_info,
  const SDP &sdp, const Block_Diagonal_Cholesky &X_cholesky,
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
    // SchurComplementCholesky = L', the Cholesky decomposition of the
    // Schur complement matrix S.
    Schur_Complement_Cholesky schur_complement_cholesky;

    // SchurOffDiagonal = L'^{-1} FreeVarMatrix, needed in solving the
    // Schur complement equation.
    Block_Matrix schur_off_diagonal;

    // Compute SchurComplement and prepare to solve the Schur
    // complement equation for dx, dy
    initialize_schur_complement_solver(
      env, block_info, sdp, A_X_inv, A_Y, schur_complement_cholesky,
      schur_inverse_words, schur_off_diagonal, Q, timers, verbosity);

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
        return;
      }

    // R = mu * I - XY
    // R_error = maxAbs(R)
    R_error = compute_R_error(mu, minus_XY, timers);

    {
      Scoped_Timer predictor_timer(timers,
                                   "computeSearchDirection(betaPredictor)");

      // Compute the predictor solution for (dx, dX, dy, dY)
      beta_predictor = predictor_centering_parameter(
        parameters, is_primal_and_dual_feasible);
      compute_search_direction(block_info, sdp, *this, minus_XY, PY,
                               schur_complement_cholesky, schur_off_diagonal,
                               X_cholesky, beta_predictor, mu,
                               primal_residue_p, false, Q, dx, dX, dy, dY);
    }

    // Compute the corrector solution for (dx, dX, dy, dY)
    {
      Scoped_Timer corrector_timer(timers,
                                   "computeSearchDirection(betaCorrector)");
      beta_corrector = corrector_centering_parameter(
        parameters, X, dX, Y, dY, mu, is_primal_and_dual_feasible,
        total_psd_rows);

      compute_search_direction(block_info, sdp, *this, minus_XY, PY,
                               schur_complement_cholesky, schur_off_diagonal,
                               X_cholesky, beta_corrector, mu,
                               primal_residue_p, true, Q, dx, dX, dy, dY);
    }

    // Calculate condition numbers for Cholesky matrices
    update_cond_numbers(Q, block_info, schur_complement_cholesky, X_cholesky,
                        Y_cholesky, timers, Q_cond_number,
                        max_block_cond_number, max_block_cond_number_name);
  }
  // Compute step-lengths that preserve positive definiteness of X, Y
  primal_step_length
    = step_length(X_cholesky, X, dX, parameters.step_length_reduction,
                  "stepLength(XCholesky)", timers);

  dual_step_length
    = step_length(Y_cholesky, Y, dY, parameters.step_length_reduction,
                  "stepLength(YCholesky)", timers);

  // If our problem is both dual-feasible and primal-feasible,
  // ensure we're following the true Newton direction.
  if(is_primal_and_dual_feasible)
    {
      primal_step_length = Min(primal_step_length, dual_step_length);
      dual_step_length = primal_step_length;
    }

  // Update the primal point (x, X) += primalStepLength*(dx, dX)
  axpy(primal_step_length, dx, x);
  dX *= primal_step_length;

  X += dX;

  // Update the dual point (y, Y) += dualStepLength*(dy, dY)
  Axpy(dual_step_length, dy, y);
  dY *= dual_step_length;

  Y += dY;
}
}
