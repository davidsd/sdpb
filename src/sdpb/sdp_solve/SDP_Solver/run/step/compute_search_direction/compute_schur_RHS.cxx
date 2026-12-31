#include "compute_search_direction.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"

namespace Sdpb
{
// Compute the vector r_x on the right-hand side of the Schur
// complement equation:
//
// {{S, -B}, {B^T, 0}} . {dx, dy} = {r_x, r_y}
//
// where S = SchurComplement and B = FreeVarMatrix.  Specifically,
//
// r_x[p] = -dual_residues[p] - Tr(A_p Z)              for 0 <= p < P
//
// where P = primalObjective.size()
//
// Inputs:
// - sdp, an SDP
// - dual_residues, a Vector of length P
// - Z = X^{-1} (PrimalResidues Y - R)
// Outputs:
// - r_x, a Vector of length P

void compute_schur_RHS(const Block_Info &block_info, const SDP &sdp,
                       const Block_Vector &dual_residues,
                       const Paired_Block_Diagonal_Matrix &Z, Block_Vector &dx)
{
  dx = dual_residues;
  dx *= -1;

  // dx[p] -= Tr(A_p Z)
  parallel_for(block_info.block_indices.size(), [&](const size_t index) {
    const size_t block_index(block_info.block_indices[index]),
      dx_block_size(block_info.num_points[block_index]);
    parallel_for_each_pair(
      block_info.dimensions[block_index],
      [&](const size_t row_block, const size_t column_block) {
        Matrix_View dx_sub_block(get_subvector(dx.blocks[index], row_block,
                                               column_block, dx_block_size));
        for(const size_t parity : {0, 1})
          {
            const auto &bilinear_bases_block
              = sdp.bilinear_bases[2 * index + parity];
            const size_t Z_block_size(bilinear_bases_block.Height());

            Matrix Z_times_q(Z_block_size, dx_block_size);
            Gemm(Orientation::NORMAL, Orientation::NORMAL, BigFloat(1),
                 get_submatrix(Z.get_block(index, parity), row_block,
                               column_block, Z_block_size),
                 bilinear_bases_block, BigFloat(0), Z_times_q);

            // Diagonal elements of q^T Z q
            Matrix q_Z_q(dx_block_size, 1);
            ColumnDots(bilinear_bases_block, Z_times_q, q_Z_q);
            dx_sub_block -= q_Z_q;
          }
      });
  });
}
}
