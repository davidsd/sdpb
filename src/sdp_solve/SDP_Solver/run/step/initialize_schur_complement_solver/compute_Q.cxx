#include "sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdp_solve/SDP.hxx"
#include "sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context.hxx"
#include "sdp_solve/SDP_Solver/run/bigint_syrk/Matrix_Normalizer.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/Multimodular_Block_Factor.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/Trsm_Pool_Specs.hxx"
#include "sdp_solve/memory_estimates.hxx"
#include "sdpb_util/Timers/Timers.hxx"

// schur_off_diagonal = L^{-1} B
void initialize_schur_off_diagonal(
  const Environment &env, const SDP &sdp, const Block_Info &block_info,
  const Block_Diagonal_Matrix &schur_complement,
  Block_Matrix &schur_off_diagonal,
  Block_Diagonal_Matrix &schur_complement_cholesky, Timers &timers,
  El::Matrix<int32_t> &block_timings_ms, const bool multimodular_trsm,
  const Verbosity verbosity)
{
  schur_off_diagonal.blocks.clear();
  // Setting correct width is needed for Block_Matrix_Normalizer.
  // TODO: refactor Block_Matrix to ensure correct block width for all blocks
  schur_off_diagonal.width = sdp.dual_objective_b.Height();
  schur_off_diagonal.blocks.reserve(schur_complement_cholesky.blocks.size());

  size_t num_blocks_local = schur_complement_cholesky.blocks.size();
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
  for(size_t block = 0; block < num_blocks_local; ++block)
    {
      const auto global_block_index = block_info.block_indices.at(block);
      auto block_index_string = std::to_string(global_block_index);
      // --multimodularTrsm: Cholesky and L^{-1} B with multimodular BLAS,
      // see SDP_Solver/run/multimodular/Readme.md
      std::unique_ptr<Multimodular_Block_Factor> multimodular_factor;
      if(multimodular_trsm)
        {
          Multimodular_Blas_Config config;
          apply_multimodular_test_overrides(config);
          multimodular_factor = std::make_unique<Multimodular_Block_Factor>(
            schur_complement.blocks[block], config, true, trsm_pool,
            trsm_pool != nullptr ? trsm_pool->find(global_block_index)
                                 : nullptr);
        }
      {
        Scoped_Timer cholesky_timer(timers, "cholesky_" + block_index_string);
        try
          {
            if(multimodular_factor)
              {
                multimodular_factor->cholesky(
                  schur_complement.blocks[block],
                  schur_complement_cholesky.blocks[block], timers);
              }
            else
              {
                schur_complement_cholesky.blocks[block]
                  = schur_complement.blocks[block];
                Cholesky(El::UpperOrLowerNS::LOWER,
                         schur_complement_cholesky.blocks[block]);
              }
          }
        catch(std::exception &e)
          {
            RUNTIME_ERROR(
              "Error when computing Cholesky decomposition of block_",
              global_block_index, ": ", e.what());
          }
        block_timings_ms(global_block_index, 0)
          += cholesky_timer.elapsed_milliseconds();
      }

      // schur_off_diagonal = L^{-1} B
      Scoped_Timer solve_timer(timers, "solve_" + block_index_string);

      schur_off_diagonal.blocks.push_back(sdp.free_var_block_copy(block));
      if(multimodular_factor)
        multimodular_factor->solve(schur_off_diagonal.blocks[block], timers);
      else
        // TRSM_LARGE: see cholesky_solve (Abstract_Block_Diagonal_Matrix.hxx).
        // B has N columns (the free variables); El's default picks
        // TRSM_MEDIUM when N <= 5 * (group size). Its memory estimate in
        // run.cxx and in approx_objective's setup_solver.cxx passes TRSM_LARGE
        // too.
        El::Trsm(El::LeftOrRightNS::LEFT, El::UpperOrLowerNS::LOWER,
                 El::OrientationNS::NORMAL, El::UnitOrNonUnitNS::NON_UNIT,
                 El::BigFloat(1), schur_complement_cholesky.blocks[block],
                 schur_off_diagonal.blocks[block], false, El::TRSM_LARGE);
      block_timings_ms(global_block_index, 0)
        += solve_timer.elapsed_milliseconds();
    }
  // this rank's blocks are done: help the node's shared solves
  if(trsm_pool != nullptr)
    trsm_pool->help(pool_config, timers);
  if(verbosity >= Verbosity::trace)
    {
      print_allocation_message_per_node(
        env, "schur_off_diagonal", get_allocated_bytes(schur_off_diagonal));
      // schur_complement_cholesky was already allocated in SDP_Solver::step()
    }
}

// Q = P^T P = (L^{-1} B)^T (L^{-1} B) = schur_off_diagonal^T schur_off_diagonal
void syrk_Q(const Environment &env, Block_Matrix &schur_off_diagonal,
            BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context,
            El::DistMatrix<El::BigFloat> &Q, Timers &timers,
            El::Matrix<int32_t> &block_timings_ms, const Verbosity verbosity)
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

void compute_Q(const Environment &env, const SDP &sdp,
               const Block_Info &block_info,
               const Block_Diagonal_Matrix &schur_complement,
               Block_Matrix &schur_off_diagonal,
               Block_Diagonal_Matrix &schur_complement_cholesky,
               BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context,
               El::DistMatrix<El::BigFloat> &Q, Timers &timers,
               El::Matrix<int32_t> &block_timings_ms,
               const bool multimodular_trsm, const Verbosity verbosity)
{
  Scoped_Timer timer(timers, "Q");

  initialize_schur_off_diagonal(env, sdp, block_info, schur_complement,
                                schur_off_diagonal, schur_complement_cholesky,
                                timers, block_timings_ms, multimodular_trsm,
                                verbosity);
  syrk_Q(env, schur_off_diagonal, bigint_syrk_context, Q, timers,
         block_timings_ms, verbosity);
}