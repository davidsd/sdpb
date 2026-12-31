#include "compute_bilinear_pairings.hxx"

namespace Sdpb
{
void compute_bilinear_pairings(const Block_Diagonal_Cholesky &X_cholesky,
                               Paired_Block_Diagonal_Matrix &Y,
                               const std::vector<Matrix> &bases_blocks,
                               Paired_Block_Diagonal_Matrix &A_X_inv,
                               Paired_Block_Diagonal_Matrix &A_Y,
                               Timers &timers)
{
  Scoped_Timer congruence_timer(timers, "bilinear_pairings");
  compute_A_X_inv(X_cholesky, bases_blocks, A_X_inv);

  // For the products with Y in compute_A_Y() and in step()
  parallel_for(Y.blocks.size(), [&](const size_t index) {
    Y.blocks[index].keep_residues(Residues_Of::columns);
  });
  compute_A_Y(Y, bases_blocks, A_Y);
}
}
