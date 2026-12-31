#include "compute_bilinear_pairings.hxx"

namespace Sdpb
{
// A_X_inv = bilinear_base^T X^{-1} bilinear_base for each block

void compute_A_X_inv(const Block_Diagonal_Cholesky &X_cholesky,
                     const std::vector<Matrix> &bases_blocks,
                     Paired_Block_Diagonal_Matrix &A_X_inv)
{
  SDPB_ASSERT_EQUAL(X_cholesky.blocks.size(), bases_blocks.size());
  SDPB_ASSERT_EQUAL(A_X_inv.blocks.size(), bases_blocks.size());
  parallel_for(bases_blocks.size(), [&](const size_t index) {
    // L^{-1} bilinear_base, where X = L L^T
    Matrix temp_space(bases_blocks[index]);
    X_cholesky.blocks[index].lower_triangular_solve(temp_space);
    Syrk(temp_space, A_X_inv.blocks[index]);
  });
}
}
