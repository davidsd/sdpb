#include "compute_residues_and_errors.hxx"

namespace Sdpb
{
// Compute the residue
//
// p[n] = dualObjective[n] - (FreeVarMatrix^T x)_n  for 0 <= n < N
//
// and the corresponding primal error max(|p_i|)

void compute_primal_residues_and_error_p_b_Bx(const Block_Info &block_info,
                                              const SDP &sdp,
                                              const Block_Vector &x,
                                              Matrix &primal_residue_p,
                                              BigFloat &primal_error)
{
  const size_t num_blocks = block_info.block_indices.size();
  const int64_t N = sdp.dual_objective_b.Height();
  std::vector<Matrix> minus_Bx(num_blocks);
  parallel_for(num_blocks, [&](const size_t index) {
    minus_Bx[index] = Matrix(N, 1);
    Gemv(Orientation::TRANSPOSE, BigFloat(-1),
         sdp.free_var_matrix.blocks[index], x.blocks[index], BigFloat(0),
         minus_Bx[index]);
  });
  primal_residue_p = Sum(minus_Bx, N);
  // Only once in the sum over all processes
  if(mpi::Rank() == 0)
    primal_residue_p += sdp.dual_objective_b;

  Matrix primal_residue(primal_residue_p);
  AllReduce(primal_residue, mpi::COMM_WORLD);
  primal_error = MaxAbs(primal_residue);
}
}
