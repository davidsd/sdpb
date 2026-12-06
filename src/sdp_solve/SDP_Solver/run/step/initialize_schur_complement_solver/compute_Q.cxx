#include "sdp_solve/precision_fallback.hxx"
#include "compute_schur_complement.hxx"
#include "sdp_solve/Block_Matrix/Flat_Matrix_Workspace.hxx"
#include "sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdp_solve/Block_Matrix/Flat_Block_Matrix.hxx"
#include "sdpb_util/kernel_precision.hxx"
#include "sdp_solve/SDP.hxx"
#include "sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context.hxx"
#include "sdp_solve/SDP_Solver/run/bigint_syrk/Matrix_Normalizer.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/Multimodular_Block_Factor.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/Trsm_Pool_Specs.hxx"
#include "sdp_solve/memory_estimates.hxx"
#include "sdpb_util/Timers/Timers.hxx"

// schur_off_diagonal = L^{-1} B
//
// The factor and the solved right-hand side are formed in their flat limbs.
// The arithmetic kernels receive Elemental matrix views of those limbs.
void initialize_schur_off_diagonal(
  const Environment &env, const SDP &sdp, const Block_Info &block_info,
  const Fixed_Width_Bilinear::Pairings &A_X_inv,
  const Fixed_Width_Bilinear::Pairings &A_Y, const El::Grid &group_grid,
  Flat_Block_Matrix &schur_off_diagonal,
  Flat_Block_Matrix &schur_complement_cholesky, Timers &timers,
  El::Matrix<int32_t> &block_timings_ms, const bool multimodular_trsm,
  const Verbosity verbosity, Flat_Matrix_Workspace &workspace)
{
  const size_t num_blocks_local = block_info.block_indices.size();
  schur_off_diagonal.blocks.clear();
  // Setting correct width is needed for Block_Matrix_Normalizer.
  // TODO: refactor Block_Matrix to ensure correct block width for all blocks
  schur_off_diagonal.width = sdp.dual_objective_b.Height();
  schur_off_diagonal.blocks.reserve(num_blocks_local);
  schur_complement_cholesky.blocks.clear();
  schur_complement_cholesky.blocks.reserve(num_blocks_local);

  // The solves of the blocks on grids of several ranks are shared among all
  // ranks of the node (multimodular/Trsm_Pool.hxx). Every rank of the node
  // lists the same blocks, from the block mapping.
  Trsm_Pool *trsm_pool = nullptr;
  Multimodular_Blas_Config pool_config;
  if(multimodular_trsm)
    {
      apply_multimodular_test_overrides(pool_config);
      std::vector<std::vector<int>> group_heights;
      const auto specs = trsm_pool_specs(
        block_info, int(sdp.dual_objective_b.Height()), &group_heights);
      trsm_pool = get_trsm_pool(block_info.node_comm, specs, pool_config,
                                group_heights);
      if(trsm_pool != nullptr)
        trsm_pool->begin_iteration();
    }
  // Consume each Schur block while the producer owns it. The pooled solves
  // keep their original local order.
  size_t block = 0;
  auto factor_block =
    [&](const auto &layout, El::Int n,
        const Fixed_Width_Bilinear::Schur_Fill &fill) {
      const auto global_block_index = block_info.block_indices.at(block);
      const auto block_index_string = std::to_string(global_block_index);
      auto &factor = schur_complement_cholesky.blocks.emplace_back();
      factor.zeros(layout, n, n);
      std::unique_ptr<Multimodular_Block_Factor> multimodular_factor;
      bool cholesky_failed = false;
      workspace.write(factor, [&](auto &L) {
        fill(L);
        if(multimodular_trsm)
          {
            Multimodular_Blas_Config config;
            apply_multimodular_test_overrides(config);
            config.collective_failure = true;
            multimodular_factor = std::make_unique<Multimodular_Block_Factor>(
              L, config, true, trsm_pool,
              trsm_pool != nullptr ? trsm_pool->find(global_block_index)
                                   : nullptr);
          }
        {
          Scoped_Timer cholesky_timer(timers,
                                      "cholesky_" + block_index_string);
          try
            {
              if(multimodular_factor)
                {
                  multimodular_factor->cholesky(L, L, timers);
                }
              else
                {
                  Cholesky(El::UpperOrLowerNS::LOWER, L);
                }
            }
          catch(std::exception &)
            {
              precision_fallback::note_block_failure(global_block_index);
              cholesky_failed = true;
              // Helpers must not wait for a pooled block that will
              // never open
              if(trsm_pool != nullptr && multimodular_factor
                 && multimodular_factor->pool_slot() != nullptr)
                trsm_pool->abandon(*multimodular_factor->pool_slot());
              // a harmless factor, before skipping its solve; the step is
              // dropped anyway
              El::Identity(L, L.Height(), L.Width());
              multimodular_factor.reset();
            }
          block_timings_ms(global_block_index, 0)
            += cholesky_timer.elapsed_milliseconds();
        }
      });
      Scoped_Timer solve_timer(timers, "solve_" + block_index_string);
      auto &W = schur_off_diagonal.blocks.emplace_back();
      const auto &B = sdp.free_var_matrix.blocks.at(block);
      mp_limb_t *pool_records = nullptr;
      if(multimodular_factor && multimodular_factor->pool_slot())
        pool_records = trsm_pool->B_memory(*multimodular_factor->pool_slot());
      if(sdp.sparse_free_var_matrix)
        sdp.free_var_matrix_sparse.at(block).initialize_rhs(W, B.Grid(),
                                                            pool_records);
      else
        {
          W.zeros(B, B.Height(), B.Width(), nullptr, pool_records);
          workspace.write(W, [&](auto &rhs) { rhs = B; });
        }
      // All ranks of this block must take the same path. Its failed factor
      // is the identity and W already holds B, so its solve has no work.
      const bool skip_solve = El::mpi::AllReduce(int(cholesky_failed),
                                                 El::mpi::MAX, B.Grid().Comm());
      if(!skip_solve && multimodular_factor)
        multimodular_factor->solve(W, workspace, timers);
      else if(!skip_solve)
        {
          Flat_Matrix_Workspace factor_view;
          const auto &L = factor_view.read(factor);
          workspace.write(W, [&](auto &rhs) {
            // TRSM_LARGE: see cholesky_solve
            // (Abstract_Block_Diagonal_Matrix.hxx). B has N columns (the free
            // variables); El's default picks TRSM_MEDIUM when
            // N <= 5 * (group size). Its memory estimate in run.cxx and in
            // approx_objective's setup_solver.cxx passes TRSM_LARGE too.
            El::Trsm(El::LEFT, El::LOWER, El::NORMAL, El::NON_UNIT,
                     El::BigFloat(1), L, rhs, false, El::TRSM_LARGE);
          });
        }
      block_timings_ms(global_block_index, 0)
        += solve_timer.elapsed_milliseconds();
      ++block;
    };
  compute_schur_complement(block_info, A_X_inv, A_Y, group_grid, factor_block,
                           timers);
  ASSERT_EQUAL(block, num_blocks_local);
  // this rank's blocks are done: help the node's shared solves
  if(trsm_pool != nullptr)
    trsm_pool->help(pool_config, timers, workspace);
  if(const int failed = precision_fallback::agree_block_failure())
    {
      precision_fallback::fire("cholesky_schur", failed - 1);
      throw precision_fallback::Cholesky_Failure();
    }
  if(verbosity >= Verbosity::trace)
    {
      print_allocation_message_per_node(
        env, "schur_off_diagonal", get_allocated_bytes(schur_off_diagonal));
      // schur_complement_cholesky was already allocated in SDP_Solver::step()
    }
}

// Q = P^T P = (L^{-1} B)^T (L^{-1} B) = schur_off_diagonal^T schur_off_diagonal
// TMatrix: Flat_Block_Matrix (W) or Block_Matrix (sdpa_solve's)
template <class TMatrix>
void syrk_Q_any(const Environment &env, TMatrix &schur_off_diagonal,
                BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context,
                El::DistMatrix<El::BigFloat> &Q, Timers &timers,
                El::Matrix<int32_t> &block_timings_ms,
                const Verbosity verbosity)
{
  Scoped_Timer syrk_timer(timers, "syrk");

  // Normalize P columns and multiply by 2^N
  Scoped_Timer normalizer_timer(timers, "normalize_P");
  const auto normalizer
    = normalize_and_shift<Matrix_Normalization_Kind::COLUMNS>(
      schur_off_diagonal, El::gmp::Precision(), El::mpi::COMM_WORLD);
  if(verbosity >= Verbosity::trace)
    {
      print_allocation_message_per_node(env, "Matrix_Normalizer",
                                        get_allocated_bytes(normalizer.norms));
    }
  normalizer_timer.stop();

  // Calculate Q = P^T P
  constexpr auto uplo = El::UPPER;
  bigint_syrk_context.bigint_syrk_blas(uplo, schur_off_diagonal.blocks, Q,
                                       timers, block_timings_ms);

  // Remove normalization
  Scoped_Timer restore_timer(timers, "restore_P_Q");
  normalizer.restore(schur_off_diagonal);
  restore_syrk_output(uplo, normalizer, Q);
}

void syrk_Q(const Environment &env, Flat_Block_Matrix &schur_off_diagonal,
            BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context,
            El::DistMatrix<El::BigFloat> &Q, Timers &timers,
            El::Matrix<int32_t> &block_timings_ms, const Verbosity verbosity)
{
  syrk_Q_any(env, schur_off_diagonal, bigint_syrk_context, Q, timers,
             block_timings_ms, verbosity);
}
void syrk_Q(const Environment &env, Block_Matrix &P,
            BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context,
            El::DistMatrix<El::BigFloat> &Q, Timers &timers,
            El::Matrix<int32_t> &block_timings_ms, const Verbosity verbosity)
{
  syrk_Q_any(env, P, bigint_syrk_context, Q, timers, block_timings_ms,
             verbosity);
}

void compute_Q(const Environment &env, const SDP &sdp,
               const Block_Info &block_info,
               const Fixed_Width_Bilinear::Pairings &A_X_inv,
               const Fixed_Width_Bilinear::Pairings &A_Y,
               const El::Grid &group_grid,
               Flat_Block_Matrix &schur_off_diagonal,
               Flat_Block_Matrix &schur_complement_cholesky,
               BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context,
               El::DistMatrix<El::BigFloat> &Q, Timers &timers,
               El::Matrix<int32_t> &block_timings_ms,
               const bool multimodular_trsm, const Verbosity verbosity,
               Flat_Matrix_Workspace &workspace)
{
  Scoped_Timer timer(timers, "Q");

  initialize_schur_off_diagonal(env, sdp, block_info, A_X_inv, A_Y, group_grid,
                                schur_off_diagonal, schur_complement_cholesky,
                                timers, block_timings_ms, multimodular_trsm,
                                verbosity, workspace);
  syrk_Q(env, schur_off_diagonal, bigint_syrk_context, Q, timers,
         block_timings_ms, verbosity);
}