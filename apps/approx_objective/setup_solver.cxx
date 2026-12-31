#include "Approx_Objective.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/compute_bilinear_pairings/compute_bilinear_pairings.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/initialize_schur_complement_solver/initialize_schur_complement_solver.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

namespace Sdpb
{
Schur_Factors::Schur_Factors(const Environment &env,
                             const Block_Info &block_info, const SDP &sdp,
                             Solver_State &state, Timers &timers,
                             const Verbosity verbosity)
    : Q(sdp.dual_objective_b.Height(), mpi::COMM_WORLD)
{
  const auto sizes = block_info.bilinear_pairing_block_sizes();
  const auto &indices = block_info.block_indices;
  Paired_Block_Diagonal_Matrix A_X_inv(sizes, indices), A_Y(sizes, indices);
  {
    Block_Diagonal_Cholesky X_cholesky;
    rethrow_on_all_processes("Cholesky decomposition of the saved X", [&] {
      cholesky_decomposition(
        state.X, Cholesky_Factor::Prepare::solves_and_step_length, X_cholesky,
        indices, "X", Precision_Failure_Reason::cholesky_X);
    });
    compute_bilinear_pairings(X_cholesky, state.Y, sdp.bases_blocks, A_X_inv,
                              A_Y, timers);
  }
  // The last direction may have used fewer bits, and was computed before
  // the final step. Use all digits at the saved point.
  std::vector<std::optional<Inverse_Precision>> inverse_precision;
  if(const auto failure = initialize_schur_complement_solver(
       env, block_info, sdp, A_X_inv, A_Y, std::nullopt,
       schur_complement_cholesky, inverse_precision, schur_off_diagonal, Q,
       timers, verbosity))
    throw Higher_Precision_Needed(*failure);
}
}
