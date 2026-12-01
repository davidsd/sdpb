#include "../SDP_Solver.hxx"
#include "sdp_solve/Block_Info/matrix_sizes.hxx"
#include "sdpb_util/assert.hxx"

#include <algorithm>
#include <cmath>

SDP_Solver::SDP_Solver(const Solver_Parameters &parameters,
                       const Verbosity &verbosity,
                       const bool &require_initial_checkpoint,
                       const Block_Info &block_info, const El::Grid &grid,
                       const size_t &dual_objective_b_height, const SDP *sdp)
    : x(block_info.schur_block_sizes(), block_info.block_indices, grid),
      X(block_info.psd_matrix_block_sizes(), block_info.block_indices, grid),
      y(std::vector<size_t>(block_info.num_points.size(),
                            dual_objective_b_height),
        block_info.block_indices, grid),
      Y(X),
      primal_residues(X),
      dual_residues(block_info.schur_block_sizes(), block_info.block_indices,
                    grid),
      current_generation(0)
{
  if(!load_checkpoint(parameters.checkpoint_in, block_info, verbosity,
                      require_initial_checkpoint))
    {
      X.set_zero();
      Y.set_zero();
      for(auto &block : x.blocks)
        {
          El::Zero(block);
        }
      for(auto &block : y.blocks)
        {
          El::Zero(block);
        }

      // X = \Omega_p I
      X.add_diagonal(parameters.initial_matrix_scale_primal);
      // Y = \Omega_d I
      Y.add_diagonal(parameters.initial_matrix_scale_dual);

      // The two-set encoding's start scale
      apply_encoding_start_scale(block_info, X, Y, verbosity, sdp);
    }
  if(verbosity >= Verbosity::regular && El::mpi::Rank() == 0)
    {
      const size_t num_blocks = block_info.num_points.size();
      size_t primal_dimension = 0;
      for(size_t i = 0; i < num_blocks; ++i)
        primal_dimension += block_info.get_schur_block_size(i);
      const size_t dual_dimension = dual_objective_b_height;
      El::Output("Initialize SDP solver"
                 "\n\tprimal dimension: ",
                 primal_dimension, "\n\tdual dimension: ", dual_dimension,
                 "\n\tSDP blocks: ", num_blocks);
    }
}

void apply_encoding_start_scale(const Block_Info &block_info,
                                Paired_Block_Diagonal_Matrix &X,
                                Paired_Block_Diagonal_Matrix &Y,
                                const Verbosity &verbosity, const SDP *sdp)
{
  const auto &exponents = given_initial_scale_log2();
  if(exponents.empty())
    return;
  const size_t num_blocks = block_info.num_points.size();
  ASSERT_EQUAL(exponents.size(), num_blocks,
               "control.json's initial_scale_log2 has one entry a block");
  // b = 0, a feasibility problem: B^T x = 0 sets no scale for x, and on
  // allowed gaps and sigma-epsilon points the derived start made
  // Cholesky(Q) fail at the lowest precision used while the start as given
  // passed. Callers without the SDP (sdp == nullptr) apply it.
  int nonzero = 1;
  if(sdp != nullptr)
    {
      nonzero = 0;
      const auto &b = sdp->dual_objective_b;
      for(int64_t r = 0; r < b.LocalHeight() && nonzero == 0; ++r)
        for(int64_t c = 0; c < b.LocalWidth(); ++c)
          if(b.GetLocal(r, c) != El::BigFloat(0))
            nonzero = 1;
      nonzero
        = El::mpi::AllReduce(nonzero, El::mpi::MAX, El::mpi::COMM_WORLD);
    }
  if(nonzero)
    {
      const auto &indices(block_info.block_indices);
      for(size_t b = 0; b < indices.size(); ++b)
        {
          const int64_t e = exponents.at(indices[b]);
          if(e == 0)
            continue;
          El::BigFloat up(1), down(1);
          auto *const u = up.gmp_float.get_mpf_t();
          auto *const d = down.gmp_float.get_mpf_t();
          const auto n = static_cast<mp_bitcnt_t>(e > 0 ? e : -e);
          if(e > 0)
            {
              mpf_mul_2exp(u, u, n);
              mpf_div_2exp(d, d, n);
            }
          else
            {
              mpf_div_2exp(u, u, n);
              mpf_mul_2exp(d, d, n);
            }
          for(size_t parity = 0; parity < 2; ++parity)
            {
              El::Scale(up, X.get_block(b, parity));
              El::Scale(down, Y.get_block(b, parity));
            }
        }
    }
  if(verbosity >= Verbosity::regular && El::mpi::Rank() == 0)
    {
      const auto [lo, hi]
        = std::minmax_element(exponents.begin(), exponents.end());
      const double l = std::log10(2.0);
      El::Output("Encoding start scale (control.json initial_scale_log2, "
                 "2^e_b from 10^",
                 double(*lo) * l, " to 10^", double(*hi) * l, "): ",
                 nonzero ? "b != 0, so X_b = Omega_p 2^e_b, "
                           "Y_b = Omega_d 2^-e_b"
                         : "b = 0 (feasibility), so not applied: "
                           "X = Omega_p 1, Y = Omega_d 1",
                 "");
    }
}
