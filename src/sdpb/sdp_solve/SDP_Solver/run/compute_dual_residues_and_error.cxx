#include "compute_residues_and_errors.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"

namespace Sdpb
{
// dual_residues[p] = c[p] - A[p,a,b] Y[a,b] - B[p,a] y[a]
//
// For p = (j,r,s,k), A[p,a,b] Y[a,b] is the sum over parities of the element
// (k,k) of the submatrix (r,s) of A_Y

void compute_dual_residues_and_error(const Block_Info &block_info,
                                     const SDP &sdp, const Matrix &y,
                                     const Paired_Block_Diagonal_Matrix &A_Y,
                                     Block_Vector &dual_residues,
                                     BigFloat &dual_error, Timers &timers)
{
  Scoped_Timer dual_residues_timer(timers, "computeDualResidues");

  parallel_for(block_info.block_indices.size(), [&](const size_t index) {
    const size_t block_index(block_info.block_indices[index]),
      block_size(block_info.num_points[block_index]);
    auto &dual_residues_block = dual_residues.blocks[index];

    Zero(dual_residues_block);
    parallel_for_each_pair(
      block_info.dimensions[block_index],
      [&](const size_t row_block, const size_t column_block) {
        Matrix_View residue_sub_block(get_subvector(
          dual_residues_block, row_block, column_block, block_size));
        for(const size_t parity : {0, 1})
          {
            const Matrix diagonal(
              GetDiagonal(get_submatrix(A_Y.get_block(index, parity),
                                        column_block, row_block, block_size)));
            residue_sub_block -= diagonal;
          }
      });
    // dualResidues -= B * y
    Gemv(Orientation::NORMAL, BigFloat(-1), sdp.free_var_matrix.blocks[index],
         y, BigFloat(1), dual_residues_block);
    // dualResidues += c
    dual_residues_block += sdp.primal_objective_c.blocks[index];
  });
  dual_error = dual_residues.max_abs();
}
}
