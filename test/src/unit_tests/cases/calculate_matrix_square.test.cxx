#include "catch2/catch_amalgamated.hpp"

#include <algorithm>

#include "sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context.hxx"
#include "sdp_solve/SDP_Solver/run/bigint_syrk/Matrix_Normalizer.hxx"
#include "sdp_solve/Block_Matrix/Flat_Block_Matrix.hxx"
#include "sdpb_util/bigint_shared_memory/fmpz/Fmpz_Matrix.hxx"
#include "test_util/test_util.hxx"
#include "unit_tests/util/util.hxx"

#include <El.hpp>
#include <vector>

using Test_Util::REQUIRE_Equal::diff;

namespace
{
  // Q from P stored as Flat_Block's must be Q_ref bit for bit
  void require_same_bits(const El::DistMatrix<El::BigFloat> &Q_ref,
                         const El::DistMatrix<El::BigFloat> &Q)
  {
    REQUIRE(Q.LocalHeight() == Q_ref.LocalHeight());
    REQUIRE(Q.LocalWidth() == Q_ref.LocalWidth());
    for(int iLoc = 0; iLoc < Q_ref.LocalHeight(); ++iLoc)
      for(int jLoc = 0; jLoc < Q_ref.LocalWidth(); ++jLoc)
        {
          const auto &a = Q_ref.GetLocalCRef(iLoc, jLoc).gmp_float.get_mpf_t()[0];
          const auto &b = Q.GetLocalCRef(iLoc, jLoc).gmp_float.get_mpf_t()[0];
          CAPTURE(iLoc, jLoc);
          REQUIRE(a._mp_size == b._mp_size);
          REQUIRE(a._mp_exp == b._mp_exp);
          REQUIRE(std::equal(a._mp_d, a._mp_d + std::abs(a._mp_size), b._mp_d));
        }
  }
  std::vector<Flat_Block>
  flat_blocks(const std::vector<El::DistMatrix<El::BigFloat>> &blocks)
  {
    std::vector<Flat_Block> result;
    for(const auto &block : blocks)
      result.emplace_back(block);
    return result;
  }
}

Blas_Job_Schedule<Blas_Job>
create_syrk_or_gemm_job_schedule_split_remaining_primes(
  Blas_Job::Kind kind, El::UpperOrLower uplo, size_t num_ranks,
  size_t num_primes, El::Int output_matrix_height, El::Int output_matrix_width,
  size_t split_factor);

// Helper functions for calculating Q = P^T P
// using different methods
namespace
{
  // Calculate Q = P^T P using El::Syrk
  El::Matrix<El::BigFloat>
  calculate_matrix_square_El_Syrk(const El::Matrix<El::BigFloat> &P_matrix)
  {
    El::Matrix<El::BigFloat> Q_result_El_Syrk;
    El::Syrk(El::UpperOrLowerNS::UPPER, El::OrientationNS::TRANSPOSE,
             El::BigFloat(1.0), P_matrix, Q_result_El_Syrk);
    El::MakeSymmetric(El::UpperOrLowerNS::UPPER, Q_result_El_Syrk);
    return Q_result_El_Syrk;
  }

  // Calculate Q = P^T P using El::Gemm
  El::Matrix<El::BigFloat>
  calculate_matrix_square_El_Gemm(const El::Matrix<El::BigFloat> &P_matrix)
  {
    El::Matrix<El::BigFloat> Q_result_El_Gemm;
    El::Gemm(El::OrientationNS::TRANSPOSE, El::OrientationNS::NORMAL,
             El::BigFloat(1.0), P_matrix, P_matrix, Q_result_El_Gemm);
    return Q_result_El_Gemm;
  }

  // Calculate Q = P^T P using fmpz_mat_mul_blas:
  // - Normalize, convert to fmpz (big integers)
  // - Calculate residues (mod a bunch of primes)
  // - Multiply matrices of residues via BLAS
  // - Restore the result using Chinese Remainder Theorem
  // - Convert back to BigFloat, restore
  El::Matrix<El::BigFloat> calculate_matrix_square_fmpz_mat_mul_blas(
    const El::Matrix<El::BigFloat> &P_matrix, int bits)
  {
    auto P = P_matrix;
    INFO("auto P = P_matrix;");
    CAPTURE(P);
    CAPTURE(bits);
    const auto normalizer
      = normalize_and_shift<Matrix_Normalization_Kind::COLUMNS>(P, bits);

    El::Matrix<El::BigFloat> PT;
    Transpose(P, PT);
    INFO("Transpose(P, PT);");

    Fmpz_Matrix PT_bigint(PT);
    Fmpz_Matrix P_bigint(P);
    Fmpz_Matrix Q(P.Width(), P.Width());
    if(fmpz_mat_mul_blas(Q.fmpz_matrix, PT_bigint.fmpz_matrix,
                         P_bigint.fmpz_matrix)
       == 0)
      {
        INFO(
          "fmpz_mat_mul_blas() returned 0 (probably since FLINT was compiled "
          "without BLAS), falling back to fmpz_mat_mul_multi_mod()");
        fmpz_mat_mul_multi_mod(Q.fmpz_matrix, PT_bigint.fmpz_matrix,
                               P_bigint.fmpz_matrix);
      }

    El::Matrix<El::BigFloat> Q_result;
    Q.ToBigFloatMatrix(Q_result);

    restore_syrk_output(El::UPPER, normalizer, Q_result);
    El::MakeSymmetric(El::UPPER, Q_result);
    return Q_result;
  }
}

TEST_CASE("calculate_Block_Matrix_square")
{
  INFO("input: dense tall NxK matrix P, splitted horizontally into blocks");
  INFO("output: NxN matrix Q := P^T P");
  INFO("We calculate Q with different methods, including our bigint_syrk_blas,"
       " and compare the results.");

  El::mpi::Comm comm_world = El::mpi::COMM_WORLD;
  CAPTURE(comm_world.Size());

  {
    El::mpi::Comm comm_shmem;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL,
                        &comm_shmem.comm);
    {
      INFO("TODO: the test currently doesn't work for several nodes");
      REQUIRE(El::mpi::Congruent(comm_shmem, comm_world));
    }
  }

  INFO("NB: you should run the test on 6/12/18/... ranks,"
       " e.g. mpirun -n 6 unit_tests");
  const int node_size = GENERATE(1, 2, 3, 6);
  for(int group_size : std::set{1, node_size})
    {
      DYNAMIC_SECTION("node_size=" << node_size
                                   << " group_size=" << group_size)
      {
        {
          INFO("Total number of ranks should be multiple of node_size.");
          REQUIRE(comm_world.Size() % node_size == 0);
        }
        int num_nodes = comm_world.Size() / node_size;
        CAPTURE(num_nodes);
        // Create quasi-nodes to emulate multi-node computations
        El::mpi::Comm node_comm;
        MPI_Comm_split(comm_world.comm, El::mpi::Rank() / node_size, 0,
                       &node_comm.comm);
        int node_index = comm_world.Rank() / node_size;
        REQUIRE(node_comm.Size() == node_size);

        CAPTURE(comm_world.Rank());
        CAPTURE(node_comm.Rank());
        const El::Grid node_grid(node_comm);

        El::mpi::Comm group_comm;
        MPI_Comm_split(node_comm.comm, node_comm.Rank() / group_size, 0,
                       &group_comm.comm);
        CAPTURE(group_comm.Rank());
        const int group_index_in_node = node_comm.Rank() / group_size;
        REQUIRE(node_comm.Size() % group_size == 0);
        const int num_groups_per_node = node_comm.Size() / group_size;
        const int num_groups_global = num_groups_per_node * num_nodes;
        const El::Grid group_grid(group_comm);

        int block_width = GENERATE(1, 10);
        DYNAMIC_SECTION("P_width=" << block_width)
        {
          int total_block_height = GENERATE(1, 10, 100, 1000);
          auto block_heights = Test_Util::random_split(total_block_height);
          if(block_heights.size() < num_groups_global)
            {
              // Each group should have at least one block
              total_block_height += num_groups_global - block_heights.size();
              block_heights.resize(num_groups_global, 1);
            }
          CAPTURE(block_heights);
          size_t num_blocks = block_heights.size();

          auto num_primes
            = Fmpz_Comb(El::gmp::Precision(), El::gmp::Precision(), 1,
                        total_block_height)
                .num_primes;

          auto max_block_height
            = *std::max_element(block_heights.begin(), block_heights.end());

          size_t output_split_factor;
          size_t input_split_factor;
          // We cannot use variables inside GENERATE,
          // Thus we set them below:
          constexpr auto div_ceil = [](const size_t a, const size_t b) {
            return a / b + (a % b == 0 ? 0 : 1);
          };
          switch(GENERATE(1, 2, 3))
            {
              case 1: {
                output_split_factor = 1;
                input_split_factor = 1;
                break;
              }
              case 2: {
                output_split_factor = 1;
                input_split_factor = 3;
                break;
              }
              case 3: {
                output_split_factor = div_ceil(block_width, 3);
                input_split_factor = max_block_height;
                break;
              }
            default: FAIL();
            }

          DYNAMIC_SECTION("P_height="
                          << total_block_height << " num_blocks=" << num_blocks
                          << " input_split_factor=" << input_split_factor
                          << " output_split_factor=" << output_split_factor)
          {
            int bits;
            CAPTURE(bits = El::gmp::Precision());
            int diff_precision;
            // In general, different calculations may give different results.
            // We cannot control the resulting precision exactly,
            // e.g. due to possible catastrophic cancellation.
            // If we are doing everything correctly, then we can expect
            // that results coincide up to bits/2 in most of the cases, this feels robust enough.
            // If we made a mistake, then usually the result is completely different,
            // so the test will fail.
            CAPTURE(diff_precision = bits / 2);

            // P_matrix is a tall matrix of all blocks.
            // We initialize it on rank=0 and then copy to all ranks.
            El::Matrix<El::BigFloat> P_matrix(total_block_height, block_width);
            El::Matrix<El::BigFloat> Q_result_El_Syrk(block_width,
                                                      block_width);

            {
              INFO("Initialize P_matrix and calculate local Q with builtin "
                   "Elemental and FLINT methods");
              if(El::mpi::Rank() == 0)
                {
                  P_matrix = Test_Util::random_matrix(total_block_height,
                                                      block_width);

                  // Fill with 1.0 - for easier debug:
                  // El::Fill(P_matrix, El::BigFloat(1.0));

                  Q_result_El_Syrk = calculate_matrix_square_El_Syrk(P_matrix);

                  // Double-check our result with Gemm
                  auto Q_result_El_Gemm
                    = calculate_matrix_square_El_Gemm(P_matrix);
                  DIFF(Q_result_El_Syrk, Q_result_El_Gemm);

                  // Check fmpz_mat_mul_blas, which is mathematically
                  // the same as our bigint_syrk_blas method.
                  auto Q_result_fmpz_mat_mul_blas
                    = calculate_matrix_square_fmpz_mat_mul_blas(P_matrix,
                                                                bits);
                  DIFF_PREC(Q_result_El_Syrk, Q_result_fmpz_mat_mul_blas,
                            diff_precision);
                }

              //
              El::mpi::Broadcast(P_matrix.Buffer(), P_matrix.MemorySize(), 0,
                                 El::mpi::COMM_WORLD);
              // Send copies of Q_result_El_Syrk to all ranks, to make comparison easy
              // TODO use DistMatrix instead?
              El::mpi::Broadcast(Q_result_El_Syrk.Buffer(),
                                 Q_result_El_Syrk.MemorySize(), 0,
                                 El::mpi::COMM_WORLD);
            }

            Block_Matrix P_block_matrix({}, block_width, {},
                                        El::Grid::Default());
            std::vector<size_t> block_indices;
            {
              INFO("Initialize P_block_matrix for FLINT+BLAS "
                   "multiplication");

              int global_block_offset = 0;
              for(size_t block_index = 0; block_index < block_heights.size();
                  ++block_index)
                {
                  int block_height = block_heights.at(block_index);

                  El::DistMatrix<El::BigFloat> block(block_height, block_width,
                                                     group_grid);

                  // round-robin
                  if(block_index % num_nodes == node_index
                     && block_index % num_groups_per_node
                          == group_index_in_node)
                    {
                      for(int iLoc = 0; iLoc < block.LocalHeight(); ++iLoc)
                        for(int jLoc = 0; jLoc < block.LocalWidth(); ++jLoc)
                          {
                            int global_row
                              = block.GlobalRow(iLoc) + global_block_offset;
                            int global_col = block.GlobalCol(jLoc);
                            block.SetLocal(
                              iLoc, jLoc,
                              P_matrix.Get(global_row, global_col));
                          }
                      // TODO block indices for window!
                      block_indices.push_back(block_index);
                      P_block_matrix.blocks.push_back(block);
                    }
                  global_block_offset += block_height;
                }
              // Each MPI group should get at least 1 block
              REQUIRE(!P_block_matrix.blocks.empty());
            }

            // calculate Q = P^T P using bigint_syrk_blas
            // P is split into (blas_schedule_split_factor) vertical bands
            for(size_t blas_schedule_split_factor = 1;
                blas_schedule_split_factor <= block_width;
                blas_schedule_split_factor += 3)
              DYNAMIC_SECTION(
                "blas_split_factor=" << blas_schedule_split_factor)
              {
                INFO("P matrix is split into " << blas_schedule_split_factor
                                               << " vertical bands P_I");
                INFO("The blocks Q_IJ = P_I^T * P_J are calculated in "
                     "parallel.");

                El::DistMatrix<El::BigFloat> Q_result(block_width,
                                                      block_width);
                {
                  // blocks are distributed among all ranks, thus COMM_WORLD
                  const auto normalizer
                    = normalize_and_shift<Matrix_Normalization_Kind::COLUMNS>(
                      P_block_matrix, bits, El::mpi::COMM_WORLD);
                  CAPTURE(normalizer.norms);

                  const El::UpperOrLower uplo = El::UpperOrLowerNS::UPPER;

                  auto create_job_schedule = [&blas_schedule_split_factor](
                                               const Blas_Job::Kind kind,
                                               const El::UpperOrLower uplo,
                                               const size_t num_ranks,
                                               const size_t num_primes,
                                               const int output_height,
                                               const int output_width,
                                               Verbosity verbosity) {
                    return create_syrk_or_gemm_job_schedule_split_remaining_primes(
                      kind, uplo, num_ranks, num_primes, output_height,
                      output_width, blas_schedule_split_factor);
                  };

                  // NB: group_comm.Size() is the same for everyone,
                  // otherwise we'd have to synchronize it
                  std::vector<int> group_comm_sizes_per_node(
                    num_groups_per_node, group_size);
                  std::vector<size_t> blocks_height_per_group(
                    num_groups_per_node);
                  for(const auto &block : P_block_matrix.blocks)
                    {
                      if(block.DistComm().Rank() == 0)
                        blocks_height_per_group.at(group_index_in_node)
                          += block.Height();
                    }
                  El::mpi::AllReduce(blocks_height_per_group.data(),
                                     num_groups_per_node, node_comm);

                  {
                    constexpr auto verbosity = Verbosity::none;
                    Bigint_Syrk_Config cfg(
                      node_comm, bits, num_nodes, blocks_height_per_group,
                      block_width, input_split_factor, output_split_factor);
                    BigInt_Shared_Memory_Syrk_Context context(
                      cfg, group_index_in_node, block_indices, verbosity,
                      create_job_schedule);

                    // Timers() keeps no finished timer (below --verbosity
                    // debug, upstream #308): otherwise one entry per timer
                    // start (with its MPI counters) accumulates over the
                    // grouped section's many calls, which with 656 passes
                    // passed 10 GB on 6 ranks
                    Timers timers;
                    El::Matrix<int32_t> block_timings_ms(num_blocks, 1);
                    El::Zero(block_timings_ms);
                    INFO("Calling bigint_syrk_blas()...");
                    context.bigint_syrk_blas(uplo, P_block_matrix.blocks,
                                             Q_result, timers,
                                             block_timings_ms);

                    // batch_crt (batched CRT in restore_and_reduce: a
                    // second context, made from a config with batch_crt,
                    // whose window it allocates), options.batch_residues (BLAS
                    // residues) and both must give the same Q bit for bit
                    // (the CRT twice: the second call reuses the window)
                    // options.residues_no_clear (no zeroing of the windows
                    // after the first call, beta = 0): rep 4 squares a
                    // modified P (even rows zero) with it and rep 5 without
                    // (must agree); rep 6 the original P with it, over the
                    // modified P's residues (must be Q_result).
                    auto P_modified = P_block_matrix.blocks;
                    for(auto &block : P_modified)
                      for(int iLoc = 0; iLoc < block.LocalHeight(); ++iLoc)
                        if(block.GlobalRow(iLoc) % 2 == 0)
                          for(int jLoc = 0; jLoc < block.LocalWidth(); ++jLoc)
                            block.SetLocal(iLoc, jLoc, El::BigFloat(0));
                    El::DistMatrix<El::BigFloat> Q_modified(block_width,
                                                            block_width);
                    Bigint_Syrk_Config cfg_batch(
                      node_comm, bits, num_nodes, blocks_height_per_group,
                      block_width, input_split_factor, output_split_factor,
                      true);
                    REQUIRE((cfg_batch.restored_window_bytes() > 0)
                            == Batch_Crt::supported(cfg_batch.comb()));
                    REQUIRE(cfg_batch.node_shmem_bytes()
                            == cfg.node_shmem_bytes()
                                 + cfg_batch.restored_window_bytes());
                    BigInt_Shared_Memory_Syrk_Context context_batch(
                      cfg_batch, group_index_in_node, block_indices,
                      verbosity, create_job_schedule);
                    // residues_star_vr, alone and with batch_crt
                    Bigint_Syrk_Config cfg_star(
                      node_comm, bits, num_nodes, blocks_height_per_group,
                      block_width, input_split_factor, output_split_factor,
                      false, true),
                      cfg_all(node_comm, bits, num_nodes,
                              blocks_height_per_group, block_width,
                              input_split_factor, output_split_factor, true,
                              true);
                    REQUIRE(cfg_star.node_local_bytes()
                            > cfg.node_local_bytes());
                    BigInt_Shared_Memory_Syrk_Context context_star(
                      cfg_star, group_index_in_node, block_indices, verbosity,
                      create_job_schedule),
                      context_all(cfg_all, group_index_in_node, block_indices,
                                  verbosity, create_job_schedule);
                    // rep 7: residues_star_vr alone, rep 8: with all
                    // the other flags (must be Q_result)
                    for(int rep = 0; rep < 9; ++rep)
                      {
                        CAPTURE(rep);
                        El::DistMatrix<El::BigFloat> Q_batch(block_width,
                                                             block_width);
                        const bool batch_crt
                          = rep != 2 && rep != 5 && rep != 7;
                        const bool star_vr = rep >= 7;
                        auto &ctx = star_vr ? (batch_crt ? context_all
                                                         : context_star)
                                            : (batch_crt ? context_batch
                                                         : context);
                        auto &options = ctx.options;
                        options.batch_residues
                          = rep >= 2 && rep != 5 && rep != 7;
                        options.residues_no_clear
                          = rep == 4 || rep == 6 || rep == 8;
                        ctx.bigint_syrk_blas(
                          uplo, (rep == 4 || rep == 5) ? P_modified
                                                       : P_block_matrix.blocks,
                          Q_batch, timers, block_timings_ms);
                        {
                          // The same flags on P stored as
                          // flat records: compare the independently formed
                          // dense Q_batch bit for bit
                          const auto P_flat = flat_blocks(
                            (rep == 4 || rep == 5) ? P_modified
                                                   : P_block_matrix.blocks);
                          El::DistMatrix<El::BigFloat> Q_flat(block_width,
                                                              block_width);
                          ctx.bigint_syrk_blas(uplo, P_flat, Q_flat, timers,
                                               block_timings_ms);
                          require_same_bits(Q_batch, Q_flat);
                        }
                        options = {};
                        if(rep == 4)
                          {
                            Q_modified = Q_batch;
                            continue;
                          }
                        const auto &Q_ref
                          = rep == 5 ? Q_modified : Q_result;
                        for(int iLoc = 0; iLoc < Q_result.LocalHeight();
                            ++iLoc)
                          for(int jLoc = 0; jLoc < Q_result.LocalWidth();
                              ++jLoc)
                            {
                              const auto &a = Q_ref.GetLocalCRef(iLoc, jLoc)
                                                .gmp_float.get_mpf_t()[0];
                              const auto &b = Q_batch.GetLocalCRef(iLoc, jLoc)
                                                .gmp_float.get_mpf_t()[0];
                              CAPTURE(iLoc, jLoc);
                              REQUIRE(a._mp_size == b._mp_size);
                              REQUIRE(a._mp_exp == b._mp_exp);
                              REQUIRE(std::equal(a._mp_d,
                                                 a._mp_d + std::abs(a._mp_size),
                                                 b._mp_d));
                            }
                      }

                    // the grouped syrk: P with exact zeros in groups of columns
                    // (rows by (global row / 2) mod 6: the right half zero;
                    // the first third and every fifth column zero; dense;
                    // all zero; only the last column; every odd column
                    // zero), squared grouped and dense with every
                    // combination of the other flags, must agree bit for
                    // bit. Rep 0 squares the original P first, so that
                    // residues_no_clear's windows hold other values.
                    auto P_struct = P_block_matrix.blocks;
                    for(auto &block : P_struct)
                      for(int iLoc = 0; iLoc < block.LocalHeight(); ++iLoc)
                        for(int jLoc = 0; jLoc < block.LocalWidth(); ++jLoc)
                          {
                            const int i = block.GlobalRow(iLoc);
                            const int j = block.GlobalCol(jLoc);
                            const int w = block.Width();
                            bool zero = false;
                            switch((i / 2) % 6)
                              {
                              case 0: zero = 2 * j >= w; break;
                              case 1: zero = 3 * j < w || j % 5 == 0; break;
                              case 2: break;
                              case 3: zero = true; break;
                              case 4: zero = j != w - 1; break;
                              case 5: zero = j % 2 == 1; break;
                              }
                            if(zero)
                              block.SetLocal(iLoc, jLoc, El::BigFloat(0));
                          }
                    for(int combo = 0; combo < 8; ++combo)
                      {
                        CAPTURE(combo);
                        const bool batch_crt = combo & 1;
                        const bool star_vr = combo & 2;
                        auto &ctx = star_vr ? (batch_crt ? context_all
                                                         : context_star)
                                            : (batch_crt ? context_batch
                                                         : context);
                        El::DistMatrix<El::BigFloat> Q_dense(block_width,
                                                             block_width),
                          Q_grouped(block_width, block_width);
                        ctx.options = {};
                        ctx.options.batch_residues = combo & 4;
                        ctx.options.residues_no_clear = combo >= 4;
                        // dense P_struct, then the full P (so that with
                        // residues_no_clear the windows hold its nonzero
                        // residues where P_struct is zero: the grouped
                        // product must never read them), then grouped
                        ctx.bigint_syrk_blas(uplo, P_struct, Q_dense, timers,
                                             block_timings_ms);
                        ctx.bigint_syrk_blas(uplo, P_block_matrix.blocks,
                                             Q_grouped, timers,
                                             block_timings_ms);
                        ctx.options.grouped = true;
                        ctx.bigint_syrk_blas(uplo, P_struct, Q_grouped,
                                             timers, block_timings_ms);
                        {
                          // grouped, from Flat_Block's (P_struct's
                          // zero columns dropped where a rank's column is
                          // all zero)
                          const auto P_flat = flat_blocks(P_struct);
                          El::DistMatrix<El::BigFloat> Q_flat(block_width,
                                                              block_width);
                          ctx.bigint_syrk_blas(uplo, P_flat, Q_flat, timers,
                                               block_timings_ms);
                          require_same_bits(Q_grouped, Q_flat);
                        }
                        CAPTURE(ctx.grouped_stats.active,
                                ctx.grouped_stats.num_groups,
                                ctx.grouped_stats.fraction);
                        if(input_split_factor == 1 && block_width > 2)
                          REQUIRE(ctx.grouped_stats.active);
                        // The schedule chosen by cost splits a narrow Q
                        // into tiles of one column, so no tile holds two
                        // column runs of a group. Forced splits 1 (whole
                        // tiles: several runs of a group in one syrk or gemm
                        // tile) and 3 (runs cut by tile edges) must give
                        // the same Q.
                        El::DistMatrix<El::BigFloat> Q_split1(block_width,
                                                              block_width),
                          Q_split3(block_width, block_width);
                        ctx.options.grouped_test_split = 1;
                        ctx.bigint_syrk_blas(uplo, P_struct, Q_split1, timers,
                                             block_timings_ms);
                        ctx.options.grouped_test_split = 3;
                        ctx.bigint_syrk_blas(uplo, P_struct, Q_split3, timers,
                                             block_timings_ms);
                        ctx.options.grouped_test_split = 0;
                        // negative control: with a group left out, Q must
                        // differ somewhere (checked over all ranks below)
                        El::DistMatrix<El::BigFloat> Q_skip(block_width,
                                                            block_width);
                        ctx.options.grouped_test_skip_group = 0;
                        ctx.bigint_syrk_blas(uplo, P_struct, Q_skip, timers,
                                             block_timings_ms);
                        ctx.options.grouped_test_skip_group = -1;
                        {
                          // (collective on every rank: the groups are per
                          // node, so some nodes may use the dense product)
                          int active = ctx.grouped_stats.active ? 1 : 0;
                          int differ = 0;
                          for(int iLoc = 0; iLoc < Q_dense.LocalHeight();
                              ++iLoc)
                            for(int jLoc = 0; jLoc < Q_dense.LocalWidth();
                                ++jLoc)
                              if(Q_dense.GetLocal(iLoc, jLoc)
                                 != Q_skip.GetLocal(iLoc, jLoc))
                                differ = 1;
                          active = El::mpi::AllReduce(active, El::mpi::MAX,
                                                      El::mpi::COMM_WORLD);
                          differ = El::mpi::AllReduce(differ, El::mpi::MAX,
                                                      El::mpi::COMM_WORLD);
                          if(active == 1)
                            REQUIRE(differ == 1);
                        }
                        // and P without zeros: groups of one pattern
                        El::DistMatrix<El::BigFloat> Q_full(block_width,
                                                            block_width);
                        ctx.bigint_syrk_blas(uplo, P_block_matrix.blocks,
                                             Q_full, timers,
                                             block_timings_ms);
                        ctx.options = {};
                        for(int iLoc = 0; iLoc < Q_dense.LocalHeight(); ++iLoc)
                          for(int jLoc = 0; jLoc < Q_dense.LocalWidth();
                              ++jLoc)
                            for(int which = 0; which < 4; ++which)
                              {
                                const auto &a
                                  = (which == 1 ? Q_result : Q_dense)
                                      .GetLocalCRef(iLoc, jLoc)
                                      .gmp_float.get_mpf_t()[0];
                                const auto &b
                                  = (which == 0   ? Q_grouped
                                     : which == 1 ? Q_full
                                     : which == 2 ? Q_split1
                                                  : Q_split3)
                                      .GetLocalCRef(iLoc, jLoc)
                                      .gmp_float.get_mpf_t()[0];
                                CAPTURE(iLoc, jLoc, which);
                                REQUIRE(a._mp_size == b._mp_size);
                                REQUIRE(a._mp_exp == b._mp_exp);
                                REQUIRE(std::equal(
                                  a._mp_d, a._mp_d + std::abs(a._mp_size),
                                  b._mp_d));
                              }
                      }
                  }
                  {
                    INFO("Check that normalized Q_ii = 1:");
                    // TODO: if check fails only on some rank!=0,
                    // rank=0 will hang, waiting for
                    for(int iLoc = 0; iLoc < Q_result.LocalHeight(); ++iLoc)
                      for(int jLoc = 0; jLoc < Q_result.LocalWidth(); ++jLoc)
                        {
                          int i = Q_result.GlobalRow(iLoc);
                          int j = Q_result.GlobalCol(jLoc);
                          if(i == j)
                            {
                              CAPTURE(i);
                              auto value = Q_result.GetLocal(iLoc, jLoc);
                              DIFF_PREC(value >> 2 * normalizer.bits,
                                        El::BigFloat(1), diff_precision);
                            }
                        }
                  }

                  restore_syrk_output(uplo, normalizer, Q_result);
                  El::MakeSymmetric(uplo, Q_result);
                }

                // Check the result

                CAPTURE(Q_result);

                for(int iLoc = 0; iLoc < Q_result.LocalHeight(); ++iLoc)
                  for(int jLoc = 0; jLoc < Q_result.LocalWidth(); ++jLoc)
                    {
                      CAPTURE(iLoc);
                      CAPTURE(jLoc);
                      auto global_row = Q_result.GlobalRow(iLoc);
                      auto global_col = Q_result.GlobalCol(jLoc);
                      CAPTURE(global_row);
                      CAPTURE(global_col);

                      DIFF_PREC(Q_result.GetLocal(iLoc, jLoc),
                                Q_result_El_Syrk.Get(global_row, global_col),
                                diff_precision);
                    }
              }
          }
        }
      }
    }
}