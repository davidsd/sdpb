#include "error_floor.hxx"
#include "sdp_solve/precision_fallback.hxx"
#include <set>
#include "save_c_minus_By.hxx"
#include "sdp_solve/memory_estimates.hxx"
#include "bigint_syrk/BigInt_Shared_Memory_Syrk_Context.hxx"
#include "get_syrk_Q_config.hxx"
#include "multimodular/Multimodular_Block_Factor.hxx"
#include "multimodular/Trsm_Pool_Specs.hxx"
#include "sdp_solve/SDP_Solver.hxx"
#include "step/Q_Grids.hxx"
#include "compute_bilinear_pairings/fixed_width.hxx"
#include "sdpb_util/ostream/pretty_print_bytes.hxx"

#include <boost/date_time/posix_time/posix_time.hpp>

#include <exception>
#include <memory>

// The main solver loop

namespace fs = std::filesystem;

void print_header(const Verbosity &verbosity);
void print_iteration(
  const fs::path &iterations_json_path, const int &iteration,
  const El::BigFloat &mu, const El::BigFloat &primal_step_length,
  const El::BigFloat &dual_step_length, const El::BigFloat &beta_corrector,
  const SDP_Solver &sdp_solver,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &solver_start_time,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &iteration_start_time,
  const El::BigFloat &Q_cond_number, const El::BigFloat &max_block_cond_number,
  const std::string &max_block_cond_number_name, const Verbosity &verbosity);

void compute_objectives(const SDP &sdp, const Block_Vector &x,
                        const Block_Vector &y, El::BigFloat &primal_objective,
                        El::BigFloat &dual_objective,
                        El::BigFloat &duality_gap, Timers &timers);

void compute_bilinear_pairings(
  const Block_Info &block_info, const Paired_Block_Diagonal_Matrix &X_cholesky,
  const Paired_Block_Diagonal_Matrix &Y,
  const std::vector<El::DistMatrix<El::BigFloat>> &bases_blocks,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_X_inv,
  std::array<std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>,
             2> &A_Y,
  const int fixed_width_limbs, Timers &timers);

void compute_feasible_and_termination(
  const Solver_Parameters &parameters, const El::BigFloat &primal_error,
  const El::BigFloat &dual_error, const El::BigFloat &duality_gap,
  const El::BigFloat &primal_objective, const El::BigFloat &dual_objective,
  const El::BigFloat &primal_step_length, const El::BigFloat &dual_step_length,
  const int &iteration,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &solver_start_time,
  bool &is_primal_and_dual_feasible,
  SDP_Solver_Terminate_Reason &terminate_reason, bool &terminate_now);

void compute_feasible_and_termination(
  const Solver_Parameters &parameters, const bool is_primal_feasible,
  const bool is_dual_feasible, const El::BigFloat &duality_gap,
  const El::BigFloat &primal_objective, const El::BigFloat &dual_objective,
  const El::BigFloat &primal_step_length, const El::BigFloat &dual_step_length,
  const int &iteration,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &solver_start_time,
  bool &is_primal_and_dual_feasible,
  SDP_Solver_Terminate_Reason &terminate_reason, bool &terminate_now);

El::BigFloat
compute_primal_residue_p_scale(const Block_Info &block_info, const SDP &sdp,
                               const Block_Vector &x);
El::BigFloat
compute_primal_residue_P_scale(const Block_Info &block_info, const SDP &sdp,
                               const Block_Vector &x,
                               const Paired_Block_Diagonal_Matrix &X);
El::BigFloat compute_dual_residue_scale(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &y,
  const std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
    &A_Y);

void compute_dual_residues_and_error(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &y,
  const std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
    &A_Y,
  Block_Vector &dual_residues, El::BigFloat &dual_error, Timers &timers);

void compute_primal_residues_and_error_P_Ax_X(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &x,
  const Paired_Block_Diagonal_Matrix &X,
  Paired_Block_Diagonal_Matrix &primal_residues, El::BigFloat &primal_error_P,
  Timers &timers);

void compute_primal_residues_and_error_p_b_Bx(const Block_Info &block_info,
                                              const SDP &sdp,
                                              const Block_Vector &x,
                                              Block_Vector &primal_residue_p,
                                              El::BigFloat &primal_error_p);

namespace
{
  std::unique_ptr<BigInt_Shared_Memory_Syrk_Context>
  create_syrk_Q_context_and_print_memory(
    const Environment &env, const Block_Info &block_info, const El::Grid &grid,
    const SDP &sdp, const SDP_Solver &solver,
    const Solver_Parameters &parameters, const Q_Grids &q_grids,
    const Verbosity verbosity)
  {
    // Estimate how many BigFloats will be allocated by SDPB on the current node,
    // (including what's already allocated, e.g. SDP)
    const auto &node_comm = env.comm_shared_mem;

    const auto node_reduce = [&node_comm](const size_t value) -> size_t {
      return El::mpi::AllReduce(value, node_comm);
    };

    // X, Y, primal_residues, X_chol, Y_chol, dX, dY, R, Z
    const size_t X_size = node_reduce(get_matrix_size_local(solver.X));
    const size_t X_bytes = node_reduce(get_allocated_bytes(solver.X));

    // Bilinear pairing blocks - A_X_inv, A_Y
    const size_t A_X_inv_size
      = node_reduce(get_A_X_size_local(block_info, sdp));
    const size_t A_X_inv_bytes = A_X_inv_size * bigfloat_bytes();
    // With the fixed-width Schur stage, the pairings hold only
    // their sub-blocks' diagonals, and the stage keeps the lower triangles
    const int schur_limbs = Fixed_Width_Bilinear::stage_limbs().schur;
    const size_t pairings_bytes
      = schur_limbs > 0
          ? 2 * node_reduce(get_A_X_size_local(block_info, sdp, true))
                * bigfloat_bytes()
              + node_reduce(get_retained_pairings_bytes_local(
                block_info, sdp, schur_limbs))
          : 2 * A_X_inv_bytes;

    // schur_complement, schur_complement_cholesky
    const size_t schur_complement_size
      = node_reduce(get_schur_complement_size_local(block_info));
    const size_t limbs = Flat_Block::value_limbs();
    const size_t schur_complement_cholesky_bytes
      = schur_complement_size * (1 + limbs) * sizeof(mp_limb_t);

    size_t trsm_pool_bytes = 0;

    // The same descriptor allocation serves the local Schur blocks,
    // the right-hand sides and any block of the node that this rank helps.
    std::set<size_t> pooled;
    size_t headers = 0, zero_entries = 0;
    if(parameters.multimodular_trsm && parameters.shared_block_solve)
      {
        Multimodular_Blas_Config config;
        apply_multimodular_test_overrides(config);
        const auto specs
          = trsm_pool_specs(block_info, int(sdp.dual_objective_b.Height()));
        std::vector<Trsm_Pool::Slot> slots;
        trsm_pool_bytes
          = sizeof(mp_limb_t) * Trsm_Pool::layout(specs, config, true, &slots);
        for(const auto &slot : slots)
          {
            pooled.insert(slot.spec.global_index);
            const int n = slot.spec.n;
            const int rows = slot.L_cache ? std::min(n, config.base_size) : n;
            headers = std::max(headers, size_t(rows) * n);
          }
      }
    El::DistMatrix<El::BigFloat> layout(grid);
    for(size_t b = 0; b < block_info.block_indices.size(); ++b)
      {
        const auto index = block_info.block_indices[b];
        const El::Int n = block_info.get_schur_block_size(index);
        const size_t h = El::Length(n, layout.ColShift(), layout.ColStride());
        headers = std::max(
          headers,
          h * size_t(El::Length(n, layout.RowShift(), layout.RowStride())));
        if(!sdp.sparse_free_var_matrix)
          headers = std::max(
            headers, size_t(sdp.free_var_matrix.blocks[b].LocalHeight())
                       * sdp.free_var_matrix.blocks[b].LocalWidth());
        else if(!pooled.count(index))
          {
            const auto &B = sdp.free_var_matrix_sparse[b];
            if(parameters.multimodular_trsm && grid.Size() == 1)
              headers
                = std::max(headers, size_t(B.local_height)
                                      * B.nonzero_columns_local(grid).size());
            else
              {
                headers = std::max(headers, B.dense_size_local());
                // A column absent locally can have a remote nonzero.
                const size_t missing
                  = B.local_width - B.nonzero_columns_local(grid).size();
                zero_entries
                  = std::max(zero_entries, size_t(B.local_height) * missing);
              }
          }
      }
    const size_t schur_workspace_bytes
      = node_reduce(headers * sizeof(El::BigFloat)
                    + zero_entries * limbs * sizeof(mp_limb_t));

    // Memory overhead for computing L^{-1}
    // (Trsm calls in initialize_schur_off_diagonal).
    // Sum over MPI groups the Trsm memory for the largest block of B in group.
    // With --multimodularTrsm: the multimodular factor's buffers instead.
    const size_t initialize_schur_off_diagonal_trsm_bytes = node_reduce([&] {
      size_t trsm_bytes = 0;
      if(block_info.mpi_comm.value.Rank() == 0)
        {
          // (with sparse B, sdpb, the dense size of each block of B)
          for(size_t index = 0; index < sdp.free_var_matrix.blocks.size();
              ++index)
            {
              trsm_bytes = std::max(
                trsm_bytes,
                parameters.multimodular_trsm
                  ? multimodular_block_factor_bytes(
                      sdp.free_var_block_height(index),
                      sdp.free_var_block_width(index), grid.Size(),
                      bigfloat_bytes(), Multimodular_Blas_Config(),
                      trsm_pool_bytes > 0 && grid.Size() > 1)
                  : get_trsm_bytes(sdp.free_var_block_height(index),
                                   sdp.free_var_block_width(index),
                                   grid.Height(), grid.Width(),
                                   El::TRSM_LARGE));
            }
        }
      return trsm_bytes;
    }());
    // The multimodular factor's shared windows and residues coexist with
    // the BigInt syrk's shared windows, so they reduce the memory left for
    // them. (El::Trsm's overhead is counted as before, see below.)
    const size_t multimodular_trsm_bytes
      = parameters.multimodular_trsm
          ? initialize_schur_off_diagonal_trsm_bytes
          : 0;
    // --multimodularCholeskyQ: the trailing updates' residues, on Q's grid
    const size_t multimodular_cholesky_Q_bytes
      = parameters.multimodular_cholesky_Q > 0
          ? node_reduce(multimodular_cholesky_upper_dist_bytes(
              sdp.dual_objective_b.Height(), El::Grid::Default().Height(),
              int(parameters.multimodular_cholesky_Q), [] {
                Multimodular_Blas_Config config;
                apply_multimodular_test_overrides(config);
                return config;
              }()))
          : 0;

    // #(B) = PxN
    // sdp.free_var_matrix, schur_off_diagonal
    const size_t B_size = node_reduce(get_B_size_local(sdp));
    // With sparse B (sdpb), sdp.free_var_matrix holds only empty blocks, but
    // schur_off_diagonal is dense: count B's dense size.
    // W of a block in the trsm pool is the pool's B records,
    // counted in trsm_pool_bytes
    const size_t B_pooled_size = node_reduce([&] {
      size_t size = 0;
      if(trsm_pool_bytes == 0 || !sdp.sparse_free_var_matrix)
        return size;
      for(size_t b = 0; b < sdp.free_var_matrix_sparse.size(); ++b)
        if(pooled.count(block_info.block_indices.at(b)) > 0)
          size += sdp.free_var_matrix_sparse[b].dense_size_local();
      return size;
    }());
    const size_t B_bytes
      = sdp.sparse_free_var_matrix
          ? (B_size - B_pooled_size) * bigfloat_bytes()
          : node_reduce(get_allocated_bytes(sdp.free_var_matrix));

    // #Q = NxN, distributed over all nodes.
    const size_t Q_size = node_reduce(get_Q_size_local(sdp));
    const size_t Q_bytes = Q_size * bigfloat_bytes();

    // SDP struct
    const size_t SDP_bytes = node_reduce(get_allocated_bytes(sdp));

    // SDP_Solver struct
    const size_t SDP_Solver_bytes = node_reduce(get_allocated_bytes(solver));

    // SDP_Solver::run()
    size_t SDP_Solver_run_bytes = 0;

    const auto mem_required_bytes
      = [&] { return SDP_bytes + SDP_Solver_bytes + SDP_Solver_run_bytes; };

    // X_cholesky, Y_cholesky, primal_residues, dX, dY
    SDP_Solver_run_bytes += 5 * X_bytes;

    // A_X_inv and A_Y
    SDP_Solver_run_bytes += pairings_bytes;

    // schur_complement_cholesky
    SDP_Solver_run_bytes
      += schur_complement_cholesky_bytes + schur_workspace_bytes;

    // schur_off_diagonal = L^{-1} B
    SDP_Solver_run_bytes += B_bytes;
    // Q = NxN
    SDP_Solver_run_bytes += Q_bytes;

    // --qSolveRanks: the copy of Q's factor on the solve grid (N x N
    // BigFloats over its ranks, plus receive buffers for its upper triangle),
    // and the send buffers on all ranks. --qSolveCache: N x 128 BigFloats per
    // rank of the solve grid (all ranks without --qSolveRanks).
    const size_t q_solve_bytes = node_reduce([&] {
      const size_t N = sdp.dual_objective_b.Height();
      const El::Grid *solve_grid = q_grids.solve_grid();
      const bool in_solve_grid = solve_grid == nullptr || solve_grid->InGrid();
      size_t bytes = 0;
      if(solve_grid != nullptr)
        {
          const size_t upper = N * (N + 1) / 2;
          bytes += upper / El::mpi::Size() * bigfloat_bytes();
          if(in_solve_grid)
            bytes += (N * N + upper) / solve_grid->Size() * bigfloat_bytes();
        }
      if(parameters.q_solve_cache && in_solve_grid)
        bytes += N * 128 * bigfloat_bytes();
      return bytes;
    }());
    SDP_Solver_run_bytes += q_solve_bytes;
    // the shared block solve's window (also counted against
    // --maxSharedMemory)
    SDP_Solver_run_bytes += trsm_pool_bytes;

    const auto cfg = get_syrk_Q_config(
      block_info, sdp, parameters.max_memory, parameters.max_shared_memory,
      mem_required_bytes()
        + std::max(
          std::max(multimodular_trsm_bytes, multimodular_cholesky_Q_bytes),
          3 * X_bytes),
      parameters.batch_crt, parameters.residues_star_vr, trsm_pool_bytes);

    // Add schur_complement + (syrk_S() or Trsm() temporary allocations)
    // from initialize_schur_complement_solver()
    // or XY,R,Z from compute_search_direction().
    // (when allocations do not coexist, we choose maximum size instead of adding both)
    // TODO implement RAII-like simulation of memory allocations/deallocations,
    // to automatically track and print max memory usage.
    const size_t initialize_schur_complement_solver_local_bytes = std::max(
      cfg.node_local_bytes(), initialize_schur_off_diagonal_trsm_bytes);
    const size_t initialize_schur_complement_solver_total_bytes
      = initialize_schur_complement_solver_local_bytes
        + cfg.node_shmem_bytes();
    SDP_Solver_run_bytes
      += std::max(initialize_schur_complement_solver_local_bytes, 3 * X_bytes);
    // Shared memory windows are allocated in the beginning, so they should be always included.
    SDP_Solver_run_bytes += cfg.node_shmem_bytes();

    if(node_comm.Rank() == 0 && verbosity >= Verbosity::debug)
      {
        // Print memory estimates

        std::vector<std::pair<std::string, size_t>> num_elements_per_category{
          {"X", X_size},
          {"A_X_inv", A_X_inv_size},
          {"schur_complement", schur_complement_size},
          {"B", B_size},
          {"Q", Q_size},
        };

        std::vector<std::pair<std::string, size_t>> bytes_per_category{
          {"Initial MemAvailable (at SDPB start)",
           env.initial_node_mem_available()},
          {"BigFloat size", bigfloat_bytes()},
          {"Total SDPB memory estimate", mem_required_bytes()},
          {"Shared memory estimate", cfg.node_shmem_bytes()},
          {"\tSDP", SDP_bytes},
          {"\tSDP_Solver", SDP_Solver_bytes},
          {"\tSDP_Solver::run()", SDP_Solver_run_bytes},
          {"\t\tinitialize_schur_complement_solver()",
           initialize_schur_complement_solver_total_bytes},
          {"\t\tflat Schur factors", schur_complement_cholesky_bytes},
          {"\t\tSchur and solve workspace", schur_workspace_bytes},
          {parameters.multimodular_trsm ? "\t\t\tmultimodular factor"
                                        : "\t\t\tEl::Trsm()",
           initialize_schur_off_diagonal_trsm_bytes},
          {"\t\t\tQ", Q_bytes},
          {"\t\t\t--multimodularCholeskyQ", multimodular_cholesky_Q_bytes},
          {"\t\t\tshared memory", cfg.node_shmem_bytes()},
          {"\t\t--qSolveRanks, --qSolveCache", q_solve_bytes},
          {"\t\tshared block solve window (shared)", trsm_pool_bytes},
        };

        std::ostringstream ss;
        El::BuildStream(ss, "node=", env.node_index(),
                        " matrix sizes and memory estimates: ");

        for(const auto &[name, size] : num_elements_per_category)
          {
            El::BuildStream(ss, "\n\t#(", name, ") = ", size, " elements");
          }
        if(cfg.restored_window_bytes() > 0)
          bytes_per_category.emplace_back("\t\t\t\t--batchCrt window",
                                          cfg.restored_window_bytes());
        for(const auto &[name, bytes] : bytes_per_category)
          {
            El::BuildStream(ss, "\n\t", name, ": ",
                            pretty_print_bytes(bytes, true));
          }
        El::BuildStream(
          ss, "\n\tShared memory configuration: ",
          "\n\t\tsyrk_Q() input split factor: ", cfg.input_split_factor,
          "\n\t\tsyrk_Q() output split factor: ", cfg.output_split_factor);
        El::Output(ss.str());
      }

    return std::make_unique<BigInt_Shared_Memory_Syrk_Context>(
      cfg, block_info.node_group_index(), block_info.block_indices, verbosity);
  }
}

SDP_Solver_Terminate_Reason SDP_Solver::run(
  const Environment &env, const Solver_Parameters &parameters,
  const Verbosity &verbosity,
  const boost::property_tree::ptree &parameter_properties,
  const Block_Info &block_info, const SDP &sdp, const El::Grid &grid,
  const std::chrono::time_point<std::chrono::high_resolution_clock> &start_time,
  const fs::path &iterations_json_path, Timers &timers,
  El::Matrix<int32_t> &block_timings_ms,
  std::unique_ptr<BigInt_Shared_Memory_Syrk_Context> *persistent_syrk_context)
{
  SDP_Solver_Terminate_Reason terminate_reason(
    SDP_Solver_Terminate_Reason::MaxIterationsExceeded);
  Scoped_Timer solver_timer(timers, "run");
  // The shared block solve's window is freed when the run ends
  // (collective over the node; skipped while an exception unwinds)
  struct Free_Trsm_Pool
  {
    ~Free_Trsm_Pool()
    {
      if(std::uncaught_exceptions() == 0)
        free_trsm_pool();
    }
  } free_trsm_pool_at_end;
  Scoped_Timer initialize_timer(timers, "initialize");
  if(verbosity >= Verbosity::regular && El::mpi::Rank() == 0)
    {
      El::Output(boost::posix_time::second_clock::local_time(),
                 " Start solver iterations");
    }

  El::BigFloat primal_step_length(0), dual_step_length(0);

  auto X_cholesky(X), Y_cholesky(X);
  if(verbosity >= Verbosity::debug)
    {
      print_allocation_message_per_node(env, "X_cholesky",
                                        get_allocated_bytes(X_cholesky));
      print_allocation_message_per_node(env, "Y_cholesky",
                                        get_allocated_bytes(Y_cholesky));
    }

  // Bilinear pairings needed for computing the Schur complement
  // matrix.  For example,
  //
  //   BilinearPairingsXInv.blocks[b].elt(
  //     (d_j+1) s + k1,
  //     (d_j+1) r + k2
  //   ) = v_{b,k1}^T (X.blocks[b]^{-1})^{(s,r)} v_{b,k2}
  //
  //     0 <= k1,k2 < block_info.num_points[j] = d_j + 1
  //     0 <= s,r < block_info.dimensions[j] = m_j
  //
  // where j corresponds to b and M^{(s,r)} denotes the (s,r)-th
  // (d_j+1)x(d_j+1) block of M.
  //
  // BilinearPairingsXInv has one block for each block of X.  The
  // dimension of BilinearPairingsXInv.block[b] is (d_j+1)*m_j.  See
  // SDP.h for more information on d_j and m_j.

  std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
    A_X_inv;

  // BilinearPairingsY is analogous to BilinearPairingsXInv, with
  // X^{-1} -> Y.

  std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
    A_Y;

  auto psd_sizes(block_info.psd_matrix_block_sizes());
  const size_t total_psd_rows
    = std::accumulate(psd_sizes.begin(), psd_sizes.end(), 0);

  Scoped_Timer initialize_bigint_syrk_context_timer(timers,
                                                    "bigint_syrk_context");
  // Optional sub-grid for the Q solves (--qSolveRanks)
  const Q_Grids q_grids(env, parameters.q_solve_ranks);
  // fixed_width_bilinear: limbs of the fixed-width pairings, 0 = off
  int fixed_width_limbs = 0;
  if(parameters.fixed_width_bilinear)
    {
      fixed_width_limbs
        = Fixed_Width_Bilinear::limbs(parameters.fixed_width_limbs);
      if(!Fixed_Width_Bilinear::supported(fixed_width_limbs))
        {
          // above 960 bits (the fixed-width kernels are the
          // behaviour where they apply)
          if(El::mpi::Rank() == 0 && verbosity >= Verbosity::regular)
            El::Output("fixed-width kernels: ", fixed_width_limbs,
                       " limbs are not supported (2 to 16); El's BigFloat "
                       "kernels are used.");
          fixed_width_limbs = 0;
        }
      else if(El::mpi::Rank() == 0 && verbosity >= Verbosity::regular)
        El::Output("fixedWidthBilinear: bilinear pairings on ",
                   fixed_width_limbs, "-limb fixed-width floats (",
                   64 * fixed_width_limbs, " bits)");
    }
  // The later fixed-width stages
  {
    auto &stage = Fixed_Width_Bilinear::stage_limbs();
    stage = Fixed_Width_Bilinear::Stage_Limbs();
    const int limbs = Fixed_Width_Bilinear::limbs(parameters.fixed_width_limbs);
    const bool ok = Fixed_Width_Bilinear::supported(limbs);
    if(parameters.fixed_width_schur_complement)
      {
        if(fixed_width_limbs > 0)
          stage.schur = fixed_width_limbs;
        // (else the pairings are El's, and so is the Schur complement)
      }
    if(parameters.fixed_width_products && ok)
      stage.products = limbs;
    if(parameters.fixed_width_constraint_sums && ok)
      stage.sums = limbs;
    if(parameters.fixed_width_cholesky && ok)
      stage.cholesky = limbs;
    if(El::mpi::Rank() == 0 && verbosity >= Verbosity::regular
       && (stage.schur > 0 || stage.products > 0 || stage.sums > 0
           || stage.cholesky > 0))
      El::Output("fixed-width stages (limbs, 0 = off): Schur complement ",
                 stage.schur, ", products ", stage.products,
                 ", constraint sums ", stage.sums, ", Cholesky ",
                 stage.cholesky);
  }
  // persistent_syrk_context (resident mode, sdpb --controlDir): the context
  // and its shared memory windows are created by the first run and reused.
  std::unique_ptr<BigInt_Shared_Memory_Syrk_Context> local_syrk_context;
  auto &syrk_context_ptr = persistent_syrk_context != nullptr
                             ? *persistent_syrk_context
                             : local_syrk_context;
  if(!syrk_context_ptr)
    syrk_context_ptr = create_syrk_Q_context_and_print_memory(
      env, block_info, grid, sdp, *this, parameters, q_grids, verbosity);
  auto &bigint_syrk_context = *syrk_context_ptr;
  // Faster paths of Q's BigInt syrk, the same Q bit for bit
  // (--batchResidues, --residuesNoClear; --batchCrt and --residuesStarVR,
  // which need memory, are in the config, see get_syrk_Q_config)
  bigint_syrk_context.options.batch_residues = parameters.batch_residues;
  bigint_syrk_context.options.residues_no_clear
    = parameters.residues_no_clear;
  bigint_syrk_context.options.grouped = parameters.grouped_syrk;
  initialize_bigint_syrk_context_timer.stop();

  initialize_timer.stop();
  auto last_checkpoint_time(std::chrono::high_resolution_clock::now());

  const bool write_iterations_json_and_c_minus_By
    = !iterations_json_path.empty();
  const auto c_minus_By_dir_path
    = write_iterations_json_and_c_minus_By
        ? iterations_json_path.parent_path() / "c_minus_By"
        : fs::path();
  if(El::mpi::Rank() == 0 && write_iterations_json_and_c_minus_By)
    {
      // Copy old out/iterations.json e.g. to out/iterations.0.json,
      // Do the same for out/c_minus_By/
      if(fs::exists(iterations_json_path))
        {
          const auto parent_dir = iterations_json_path.parent_path();
          for(size_t index = 0; index < std::numeric_limits<size_t>::max();
              ++index)
            {
              const fs::path backup_path
                = parent_dir
                  / ("iterations." + std::to_string(index) + ".json");
              if(!fs::exists(backup_path))
                {
                  if(verbosity >= Verbosity::debug)
                    El::Output("Move old ", iterations_json_path, " to ",
                               backup_path);
                  fs::rename(iterations_json_path, backup_path);

                  // move old c_minus_By
                  if(fs::exists(c_minus_By_dir_path))
                    {
                      auto c_minus_By_dir_backup_path = c_minus_By_dir_path;
                      c_minus_By_dir_backup_path.replace_extension(
                        "." + std::to_string(index));
                      if(verbosity >= Verbosity::debug)
                        El::Output("Move old ", c_minus_By_dir_path, " to ",
                                   c_minus_By_dir_backup_path);
                      if(fs::exists(c_minus_By_dir_backup_path))
                        PRINT_WARNING(c_minus_By_dir_backup_path,
                                      " exists and will be overwritten");
                      fs::rename(c_minus_By_dir_path,
                                 c_minus_By_dir_backup_path);
                    }

                  break;
                }
            }
        }

      // Open JSON array
      std::ofstream iterations_json;
      iterations_json.open(iterations_json_path);
      if(iterations_json.good())
        {
          iterations_json << "[";
        }
      else
        {
          if(!iterations_json_path.empty())
            PRINT_WARNING("Cannot write to ", iterations_json_path);
        }
    }

  print_header(verbosity);
  num_steps = 0;
  // --errorFloorFactor: the last computed scale of each residue
  // and the rows since (see the gate below)
  struct Floor_Scale
  {
    El::BigFloat value;
    int64_t age = -1; // -1: never computed
  } floor_scale_P, floor_scale_p, floor_scale_D;
  // sdpb's default floor is for objective calls only (b != 0)
  const El::BigFloat error_floor_factor
    = call_error_floor_factor(parameters, sdp.dual_objective_b);
  primal_scale_P = primal_scale_p = dual_scale = El::BigFloat(0);
  precision_fallback::request() = {};
  Flat_Matrix_Workspace schur_workspace;
  for(size_t iteration = 1;; ++iteration)
    {
      precision_fallback::current_row() = iteration;
      Scoped_Timer iteration_timer(timers,
                                   "iter_" + std::to_string(iteration));
      if(verbosity >= Verbosity::trace && El::mpi::Rank() == 0)
        {
          El::Output("Start iteration ", iteration, " at ",
                     boost::posix_time::second_clock::local_time());
        }

      // Prepare graceful exit if any process has received SIGTERM
      {
        El::byte sigterm = env.sigterm_received();
        sigterm = El::mpi::AllReduce(sigterm, El::mpi::LOGICAL_OR,
                                     El::mpi::COMM_WORLD);
        if(sigterm)
          {
            if(write_iterations_json_and_c_minus_By)
              {
                if(El::mpi::Rank() == 0)
                  {
                    std::ofstream iterations_json;
                    iterations_json.open(iterations_json_path, std::ios::app);
                    if(iterations_json.good())
                      iterations_json << "\n]";
                  }
                auto c_minus_By_path
                  = c_minus_By_dir_path / ("c_minus_By.json");
                save_c_minus_By(c_minus_By_path, block_info, sdp, y, verbosity,
                                timers);
              }
            return SDP_Solver_Terminate_Reason::SIGTERM_Received;
          }
      }

      El::byte checkpoint_now(
        std::chrono::duration_cast<std::chrono::seconds>(
          std::chrono::high_resolution_clock::now() - last_checkpoint_time)
          .count()
        >= parameters.checkpoint_interval);
      // Time varies between cores, so follow the decision of the root.
      El::mpi::Broadcast(checkpoint_now, 0, El::mpi::COMM_WORLD);
      if(checkpoint_now == true)
        {
          Scoped_Timer save_timer(timers, "save_checkpoint");
          save_checkpoint(parameters.checkpoint_out, verbosity,
                          parameter_properties);
          last_checkpoint_time = std::chrono::high_resolution_clock::now();

          if(write_iterations_json_and_c_minus_By)
            {
              auto c_minus_By_path
                = c_minus_By_dir_path
                  / ("c_minus_By." + std::to_string(iteration) + ".json");
              save_c_minus_By(c_minus_By_path, block_info, sdp, y, verbosity,
                              timers);
            }
        }
      compute_objectives(sdp, x, y, primal_objective, dual_objective,
                         duality_gap, timers);

      {
        Scoped_Timer cholesky_decomposition_timer(timers,
                                                  "choleskyDecomposition");
        precision_fallback::collecting() = true;
        cholesky_decomposition(X, X_cholesky, block_info.block_indices, "X");
        const int X_failed = precision_fallback::agree_block_failure();
        cholesky_decomposition(Y, Y_cholesky, block_info.block_indices, "Y");
        const int Y_failed = precision_fallback::agree_block_failure();
        precision_fallback::collecting() = false;
        if(X_failed > 0 || Y_failed > 0)
          {
            precision_fallback::fire(X_failed > 0 ? "cholesky_X"
                                                  : "cholesky_Y",
                                     (X_failed > 0 ? X_failed : Y_failed)
                                       - 1);
            terminate_reason = SDP_Solver_Terminate_Reason::PrecisionFallback;
            break;
          }
      }

      compute_bilinear_pairings(block_info, X_cholesky, Y, sdp.bases_blocks,
                                A_X_inv, A_Y, fixed_width_limbs, timers);
      if(verbosity >= Verbosity::trace)
        {
          print_allocation_message_per_node(env, "A_X_inv",
                                            get_allocated_bytes(A_X_inv));
          print_allocation_message_per_node(env, "A_Y",
                                            get_allocated_bytes(A_Y));
        }

      compute_dual_residues_and_error(block_info, sdp, y, A_Y, dual_residues,
                                      dual_error, timers);
      compute_primal_residues_and_error_P_Ax_X(
        block_info, sdp, x, X, primal_residues, primal_error_P, timers);

      // use y to set the sizes of primal_residue_p.  The data is
      // overwritten in compute_primal_residues_and_error_p.
      Block_Vector primal_residue_p(y);
      compute_primal_residues_and_error_p_b_Bx(
        block_info, sdp, x, primal_residue_p, primal_error_p);
      if(verbosity >= Verbosity::trace)
        {
          print_allocation_message_per_node(
            env, "primal_residue_p", get_allocated_bytes(primal_residue_p));
        }

      // --errorFloorFactor K > 0 judges P, p and d each
      // against max(threshold, K 2^-prec scale); K = 0 is SDPB's rule
      bool is_primal_feasible
        = primal_error() < parameters.primal_error_threshold,
        is_dual_feasible = dual_error < parameters.dual_error_threshold;
      if(error_floor_factor > El::BigFloat(0))
        {
          // A scale matters only when its error is not already below the
          // threshold (a larger threshold can't change a feasible verdict)
          // and is within reach of the floor: it is recomputed when the error
          // is below 100x the floor from the last computed scale, or that
          // scale is 10 rows old, and reused otherwise. So a call whose errors
          // are far above their floors (an infeasible start) or below their
          // thresholds pays (almost) nothing. A scale not needed is 0. The
          // errors are global (AllReduce): every rank takes the same branches.
          Scoped_Timer scales_timer(timers, "errorFloorScales");
          const mp_bitcnt_t prec = mpf_get_default_prec();
          const auto update = [&](Floor_Scale &f, const El::BigFloat &error,
                                  const El::BigFloat &threshold,
                                  const auto &compute) -> El::BigFloat {
            if(error < threshold)
              return El::BigFloat(0);
            const bool stale = f.age < 0 || f.age >= 10;
            if(stale
               || error < El::BigFloat(100)
                            * error_floor_threshold(
                              El::BigFloat(0), error_floor_factor,
                              f.value, prec))
              {
                f.value = compute();
                f.age = 0;
              }
            else
              ++f.age;
            return f.value;
          };
          primal_scale_P = update(
            floor_scale_P, primal_error_P, parameters.primal_error_threshold,
            [&] {
              return compute_primal_residue_P_scale(block_info, sdp, x, X);
            });
          primal_scale_p = update(
            floor_scale_p, primal_error_p, parameters.primal_error_threshold,
            [&] { return compute_primal_residue_p_scale(block_info, sdp, x); });
          dual_scale = update(
            floor_scale_D, dual_error, parameters.dual_error_threshold, [&] {
              return compute_dual_residue_scale(block_info, sdp, y, A_Y);
            });
          const auto thresholds = error_floor_thresholds(
            parameters.primal_error_threshold, parameters.dual_error_threshold,
            error_floor_factor, primal_scale_P, primal_scale_p,
            dual_scale, mpf_get_default_prec());
          is_primal_feasible = primal_error_P < thresholds.P
                               && primal_error_p < thresholds.p;
          is_dual_feasible = dual_error < thresholds.D;
        }
      bool terminate_now, is_primal_and_dual_feasible;
      compute_feasible_and_termination(
        parameters, is_primal_feasible, is_dual_feasible, duality_gap,
        primal_objective, dual_objective, primal_step_length,
        dual_step_length, iteration, start_time,
        is_primal_and_dual_feasible, terminate_reason, terminate_now);
      if(terminate_now)
        {
          break;
        }

      El::BigFloat mu, beta_corrector;
      El::BigFloat Q_cond_number;
      El::BigFloat max_block_cond_number;
      std::string max_block_cond_number_name;
      try
        {
          step(env, parameters, verbosity, total_psd_rows,
               is_primal_and_dual_feasible, block_info, sdp, grid, &q_grids,
               X_cholesky,
               Y_cholesky, A_X_inv, A_Y, primal_residue_p, bigint_syrk_context,
               schur_workspace, mu,
               beta_corrector, primal_step_length, dual_step_length, terminate_now,
               timers, block_timings_ms, Q_cond_number, max_block_cond_number,
               max_block_cond_number_name);
        }
      catch(const precision_fallback::Cholesky_Failure &)
        {
          El::AllReduce(block_timings_ms, El::mpi::COMM_WORLD);
        }

      if(verbosity >= Verbosity::trace && El::mpi::Rank() == 0)
        {
          El::Print(block_timings_ms, "block_timings, ms:");
          El::Output();
        }
      if(iteration == 1)
        {
          // One the first iteration, matrices may have many zeros, thus
          // block timings may be quite different from the next iterations.
          // Thus, we never want to write first iteration to ck/block_timings.
          if(verbosity >= Verbosity::trace && El::mpi::Rank() == 0)
            {
              El::Output("block_timings from the first iteration will be "
                         "ignored and removed.");
            }
          block_timings_ms.Empty(false);
        }

      if(precision_fallback::request().requested)
        {
          terminate_reason = SDP_Solver_Terminate_Reason::PrecisionFallback;
          break;
        }
      if(terminate_now)
        {
          terminate_reason
            = SDP_Solver_Terminate_Reason::MaxComplementarityExceeded;
          break;
        }
      num_steps = iteration;
      Scoped_Timer print_iteration_timer(timers, "print_iteration");
      print_iteration(iterations_json_path, iteration, mu, primal_step_length,
                      dual_step_length, beta_corrector, *this,
                      solver_timer.start_time(), iteration_timer.start_time(),
                      Q_cond_number, max_block_cond_number,
                      max_block_cond_number_name, verbosity);
    }

  if(write_iterations_json_and_c_minus_By)
    {
      if(El::mpi::Rank() == 0)
        {
          std::ofstream iterations_json;
          iterations_json.open(iterations_json_path, std::ios::app);
          if(iterations_json.good())
            iterations_json << "\n]";
        }
      auto c_minus_By_path = c_minus_By_dir_path / "c_minus_By.json";
      save_c_minus_By(c_minus_By_path, block_info, sdp, y, verbosity, timers);
    }
  return terminate_reason;
}
