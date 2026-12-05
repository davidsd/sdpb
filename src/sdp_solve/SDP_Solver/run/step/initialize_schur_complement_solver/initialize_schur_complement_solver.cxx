#include "sdp_solve/precision_fallback.hxx"
#include "sdp_solve/SDP_Solver/run/step/initialize_schur_complement_solver/initialize_schur_complement_solver.hxx"
#include "compute_schur_complement.hxx"
#include "sdp_solve/Block_Matrix/Flat_Matrix_Workspace.hxx"
#include "sdp_solve/Block_Matrix/Flat_Block_Matrix.hxx"
#include "sdp_solve/SDP.hxx"
#include "sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb_util/Timers/Timers.hxx"
#include "sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context.hxx"
#include "sdp_solve/memory_estimates.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/multimodular_blas.hxx"
#include "sdp_solve/SDP_Solver/run/step/Q_Grids.hxx"
#include <sstream>

// Compute the quantities needed to solve the Schur complement
// equation
//
// {{S, -B}, {B^T, 0}} . {dx, dy} = {r, s}
//
// (where S = SchurComplement, B = FreeVarMatrix), using the method
// described in the manual:
//
// - Compute S using BilinearPairingsXInv and BilinearPairingsY.
//
// - Compute the Cholesky decomposition S' = L' L'^T.
//
// - Form B' = (B U) and compute
//
//   - SchurOffDiagonal = L'^{-1} B
//   - L'^{-1} U
//   - Q = (L'^{-1} B')^T (L'^{-1} B') - {{0, 0}, {0, 1}}
//
// - Compute the LU decomposition of Q.
//
// This data is sufficient to efficiently solve the above equation for
// a given r,s.
//
// Inputs:
// - BilinearPairingsXInv, BilinearPairingsY (these are members of
//   SDPSolver, but we include them as arguments to emphasize that
//   they must be computed first)
// Workspace (members of SDPSolver which are modified by this method
// and not used later):
// - SchurComplement
// Outputs (members of SDPSolver which are modified by this method and
// used later):
// - SchurComplementCholesky
// - SchurOffDiagonal
//

void compute_Q(const Environment &env, const SDP &sdp,
               const Block_Info &block_info,
               const Fixed_Width_Bilinear::Pairings &A_X_inv,
               const Fixed_Width_Bilinear::Pairings &A_Y,
               const El::Grid &group_grid,
               Flat_Block_Matrix &schur_off_diagonal,
               Flat_Block_Matrix &schur_complement_cholesky,
               BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context,
               El::DistMatrix<El::BigFloat> &Q, Timers &timers,
               El::Matrix<int32_t> &block_timings_ms, bool multimodular_trsm,
               Verbosity verbosity, Flat_Matrix_Workspace &workspace);

void initialize_schur_complement_solver(
  const Environment &env, const Block_Info &block_info, const SDP &sdp,
  const std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
    &A_X_inv,
  const std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
    &A_Y,
  const El::Grid &group_grid, Flat_Block_Matrix &schur_complement_cholesky,
  Flat_Block_Matrix &schur_off_diagonal,
  BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context, Flat_Block &factor,
  Timers &timers, El::Matrix<int32_t> &block_timings_ms,
  const bool multimodular_trsm, const int64_t multimodular_cholesky_Q,
  const Verbosity verbosity, const Q_Grids *q_grids,
  const int cholesky_Q_node_mode, Flat_Matrix_Workspace &schur_workspace)
{
  Scoped_Timer initialize_timer(timers, "initializeSchurComplementSolver");
  // The Schur complement matrix S: a Block_Diagonal_Matrix with one
  // block for each 0 <= j < J.  SchurComplement.blocks[j] has dimension
  // (d_j+1)*m_j*(m_j+1)/2
  //
  const auto n = sdp.dual_objective_b.Height();
  auto form_factor = [&](El::DistMatrix<El::BigFloat> &Q) {
    compute_Q(env, sdp, block_info, A_X_inv, A_Y, group_grid,
              schur_off_diagonal, schur_complement_cholesky,
              bigint_syrk_context, Q, timers, block_timings_ms,
              multimodular_trsm, verbosity, schur_workspace);

    Scoped_Timer Cholesky_timer(timers, "Cholesky_Q");
    int Q_failed = 0;
    std::string Q_what;
    Multimodular_Cholesky_Dist_Timings t;
    try
      {
        if(multimodular_cholesky_Q > 0)
          {
            // El's blocked Cholesky with the trailing updates and the
            // diagonal blocks by multimodular BLAS, see
            // multimodular_cholesky_dist.cxx; cholesky_Q_node_mode: per-node
            // copies (--qCholeskyNodeDiag, --qCholeskyNodeFactor)
            Multimodular_Blas_Config config;
            apply_multimodular_test_overrides(config);
            // No per-panel timers (they would add ~5 entries per panel per
            // iteration to the timer list); Cholesky_Q times the whole.
            multimodular_cholesky_upper_dist(Q, int(multimodular_cholesky_Q),
                                             true, config, t, nullptr,
                                             cholesky_Q_node_mode);
          }
        else
          Cholesky(El::UpperOrLowerNS::UPPER, Q);
      }
    catch(std::exception &e)
      {
        Q_failed = 1;
        Q_what = exception_message(e);
      }
    if(El::mpi::AllReduce(Q_failed, El::mpi::MAX, El::mpi::COMM_WORLD))
      {
        precision_fallback::fire("cholesky_Q", -1, Q_what);
        throw precision_fallback::Cholesky_Failure();
      }
    Cholesky_timer.stop();
    // At debug verbosity, the phases of the
    // multimodular Cholesky_Q (mean and max over the ranks, its own clocks)
    if(multimodular_cholesky_Q > 0 && verbosity >= Verbosity::debug)
      {
        constexpr int N = 12;
        double v[N] = {t.diag_gather,        t.diag_factor,
                       t.panel,              t.redist,
                       t.update,             t.mm.to_int_seconds,
                       t.mm.blas_seconds,    t.mm.from_int_seconds,
                       t.mm.base_seconds,    t.redist_mc,
                       t.redist_mr,          t.redist_back},
               s[N], m[N];
        MPI_Allreduce(v, s, N, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(v, m, N, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        if(El::mpi::Rank() == 0)
          {
            const double r = El::mpi::Size();
            const char *names[N]
              = {"diag_gather", "diag_factor", "panel",       "redist",
                 "update",      "mm_to_int",   "mm_blas",     "mm_from_int",
                 "mm_base",     "redist_mc",   "redist_mr",   "redist_back"};
            std::ostringstream os;
            os << "Cholesky_Q phases (mean/max s over " << int(r)
               << " ranks, n " << Q.Height() << ", grid " << Q.Grid().Height()
               << "x" << Q.Grid().Width() << "):";
            for(int i = 0; i < N; ++i)
              os << " " << names[i] << " " << s[i] / r << "/" << m[i];
            El::Output(os.str());
          }
      }
  };
  // q_grids (may be nullptr; --qSolveRanks, see Q_Grids.hxx): leave the
  // factor on q_grids->solve_grid(). Then Q is a matrix on that grid, and
  // ranks outside it hold no part of Q. Q is moved by its upper triangle (all
  // that the solves read), the strictly lower part is zero.
  Flat_Matrix_Workspace workspace;
  if(q_grids != nullptr && q_grids->solve_grid() != nullptr)
    {
      El::DistMatrix<El::BigFloat> Q(n, n);
      form_factor(Q);
      Scoped_Timer timer(timers, "Q_to_solve_grid");
      El::DistMatrix<El::BigFloat> layout(*q_grids->solve_grid());
      factor.zeros(layout, n, n);
      workspace.write(
        factor, [&](auto &target) { copy_upper_between_grids(Q, target); });
    }
  else
    {
      El::DistMatrix<El::BigFloat> layout;
      factor.zeros(layout, n, n);
      workspace.write(factor, form_factor);
    }
  if(verbosity >= Verbosity::trace)
    {
      print_allocation_message_per_node(env, "Q", factor.allocated_bytes());
      print_allocation_message_per_node(
        env, "schur_complement_cholesky",
        get_allocated_bytes(schur_complement_cholesky));
    }
}
