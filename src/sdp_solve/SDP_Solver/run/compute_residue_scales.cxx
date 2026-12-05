#include "sdp_solve/SDP_Solver/run/compute_bilinear_pairings/fixed_width.hxx"
#include "sdp_solve/SDP_Solver.hxx"

// The sizes of the terms that cancel in SDPB's residues, for
// --errorFloorFactor (see error_floor.hxx). Computed only when that option is
// on; the residues themselves are not touched.

namespace
{
  void abs_in_place(El::DistMatrix<El::BigFloat> &M)
  {
    for(int64_t j = 0; j < M.LocalWidth(); ++j)
      for(int64_t i = 0; i < M.LocalHeight(); ++i)
        M.SetLocal(i, j, El::Abs(M.GetLocal(i, j)));
  }
  El::DistMatrix<El::BigFloat> abs_copy(const El::DistMatrix<El::BigFloat> &M)
  {
    El::DistMatrix<El::BigFloat> result(M);
    abs_in_place(result);
    return result;
  }
}

// scale_P = max over entries of |X| + sum_p |x_p| |A_p|, with |A_p| formed
// from |bilinear bases| as constraint_matrix_weighted_sum forms sum_p x_p A_p
// (El path; the upper blocks carry the sum, the lower ones |X| only, so the
// max is the same as over the symmetric matrix).
El::BigFloat
compute_primal_residue_P_scale(const Block_Info &block_info, const SDP &sdp,
                               const Block_Vector &x,
                               const Paired_Block_Diagonal_Matrix &X)
{
  auto x_block(x.blocks.begin());
  auto X_block(X.blocks.begin());
  auto bases_block(sdp.bilinear_bases.begin());
  El::BigFloat local_max(0);
  for(auto &block_index : block_info.block_indices)
    {
      const size_t block_size(block_info.num_points[block_index]);
      const auto abs_x = abs_copy(*x_block);
      for(size_t parity = 0; parity < 2; ++parity)
        {
          const auto abs_q = abs_copy(*bases_block);
          El::DistMatrix<El::BigFloat> s(abs_copy(*X_block));
          const size_t h(bases_block->Height());
          for(size_t column_block = 0;
              column_block < block_info.dimensions[block_index];
              ++column_block)
            for(size_t row_block = 0; row_block <= column_block; ++row_block)
              {
                const size_t vector_offset(
                  ((column_block * (column_block + 1)) / 2 + row_block)
                  * block_size);
                El::DistMatrix<El::BigFloat> sub_vector(
                  El::LockedView(abs_x, vector_offset, 0, block_size, 1));
                El::DistMatrix<El::BigFloat> scaled(abs_q);
                El::DiagonalScale(El::LeftOrRight::RIGHT,
                                  El::Orientation::NORMAL, sub_vector, scaled);
                El::DistMatrix<El::BigFloat> s_sub(El::View(
                  s, row_block * h, column_block * h, h, h));
                El::Gemm(El::Orientation::NORMAL, El::Orientation::TRANSPOSE,
                         El::BigFloat(column_block == row_block ? 1 : 0.5),
                         abs_q, scaled, El::BigFloat(1), s_sub);
              }
          local_max = El::Max(local_max, El::MaxAbs(s));
          ++X_block;
          ++bases_block;
        }
      ++x_block;
    }
  return El::mpi::AllReduce(local_max, El::mpi::MAX, El::mpi::COMM_WORLD);
}

// scale_p = max_n ( |b_n| + sum_blocks sum_p |B_pn| |x_p| ), summed over
// blocks as compute_primal_residues_and_error_p_b_Bx sums p.
El::BigFloat
compute_primal_residue_p_scale(const Block_Info &block_info, const SDP &sdp,
                               const Block_Vector &x)
{
  size_t index = 0;
  auto x_block(x.blocks.begin());

  El::Matrix<El::BigFloat> local;
  Zeros(local, sdp.dual_objective_b.Height(), sdp.dual_objective_b.Width());

  for(auto &block_index : block_info.block_indices)
    {
      const auto abs_x = abs_copy(*x_block);
      El::DistMatrix<El::BigFloat> s(abs_x.Grid());
      El::Zeros(s, sdp.free_var_block_width(index), 1);
      sdp.free_var_gemv_transpose(index, El::BigFloat(1), abs_x,
                                  El::BigFloat(0), s, true);
      if(block_index == 0)
        {
          // b lives on the blocks' grid, as compute_primal_residues_and_
          // error_p_b_Bx's Axpy into its residue block assumes
          El::Axpy(El::BigFloat(1), abs_copy(sdp.dual_objective_b), s);
        }
      for(int64_t row = 0; row < s.LocalHeight(); ++row)
        for(int64_t column = 0; column < s.LocalWidth(); ++column)
          local(s.GlobalRow(row), s.GlobalCol(column)) += s.GetLocal(row, column);
      ++index;
      ++x_block;
    }

  El::DistMatrix<El::BigFloat> summed;
  Zeros(summed, local.Height(), local.Width());
  const El::BigFloat zero(0);
  for(int64_t row = 0; row < local.Height(); ++row)
    for(int64_t column = 0; column < local.Width(); ++column)
      if(local(row, column) != zero)
        summed.QueueUpdate(row, column, local(row, column));
  summed.ProcessQueues();

  El::BigFloat local_max(0);
  for(int64_t row = 0; row < summed.LocalHeight(); ++row)
    for(int64_t column = 0; column < summed.LocalWidth(); ++column)
      local_max = std::max(local_max, El::Abs(summed.GetLocal(row, column)));
  return El::mpi::AllReduce(local_max, El::mpi::MAX, El::mpi::COMM_WORLD);
}

// For each p, |c_p| + sum |terms of Tr(A_p Y)| + sum_n |B_pn| |y_n|,
// term by term as compute_dual_residues_and_error forms d.
Block_Vector compute_dual_residue_scales(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &y,
  const std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
    &A_Y)
{
  auto primal_objective_c_block(sdp.primal_objective_c.blocks.begin());
  auto y_block(y.blocks.begin());

  size_t Q_index(0);
  Block_Vector scales;
  scales.blocks.reserve(block_info.block_indices.size());
  for(auto &block_index : block_info.block_indices)
    {
      El::DistMatrix<El::BigFloat> s(abs_copy(*primal_objective_c_block));
      const size_t block_size(block_info.num_points[block_index]),
        dim(block_info.dimensions[block_index]);

      for(auto &A_Y_parity : A_Y)
        {
          for(size_t column_block = 0; column_block < dim; ++column_block)
            for(size_t row_block = 0; row_block <= column_block; ++row_block)
              {
                El::DistMatrix<El::BigFloat> lower_diagonal(
                  Fixed_Width_Bilinear::sub_block_diagonal(
                    A_Y_parity[Q_index][column_block][row_block]));
                abs_in_place(lower_diagonal);

                size_t residue_row_offset(
                  ((column_block * (column_block + 1)) / 2 + row_block)
                  * block_size);

                El::DistMatrix<El::BigFloat> s_sub_block(
                  El::View(s, residue_row_offset, 0, block_size, 1));
                El::Axpy(El::BigFloat(1), lower_diagonal, s_sub_block);
              }
        }
      const auto abs_y = abs_copy(*y_block);
      sdp.free_var_gemm_vector(Q_index, El::BigFloat(1), abs_y,
                               El::BigFloat(1), s, true);

      scales.blocks.emplace_back(std::move(s));

      ++primal_objective_c_block;
      ++y_block;
      ++Q_index;
    }
  return scales;
}

El::BigFloat compute_dual_residue_scale(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &y,
  const std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
    &A_Y)
{
  return compute_dual_residue_scales(block_info, sdp, y, A_Y).max_abs();
}
