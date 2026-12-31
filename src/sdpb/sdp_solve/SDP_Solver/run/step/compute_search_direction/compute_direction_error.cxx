#include "compute_search_direction.hxx"

namespace Sdpb
{
// delta_p^T Q^{-1} delta_p, where the factor of Q is itself being tested. For
// every z
//
//   (delta_p^T z)^2 / (z^T Q z) <= delta_p^T Q^{-1} delta_p,
//
// and they are equal for z = Q^{-1} delta_p. The factor is used only for z,
// and z^T Q z = |L^{-1} B z|^2 is computed without it. So a wrong factor can't
// make the result too large, and a small error of it hardly matters. But a
// factor that is far too wrong can still hide a part of the error: then z can
// miss the direction in which the factor is wrong.
//
// The solver's dual_residues are d, and p is the sum of primal_residue_p over
// all processes. Both residues of the direction are formed with all bits, and
// from dY itself: S and L don't enter them.
Direction_Error compute_direction_error(
  const Block_Info &block_info, const SDP &sdp, const SDP_Solver &solver,
  const Schur_Complement_Cholesky &schur_complement_cholesky,
  const Q_Cholesky &Q, const Matrix &primal_residue_p, const Block_Vector &dx,
  const Matrix &dy, const Paired_Block_Diagonal_Matrix &dY, Timers &timers)
{
  Scoped_Timer timer(timers, "directionError");
  const size_t num_blocks = block_info.block_indices.size();
  const int64_t N = Q.Height();

  // delta_p = p - B^T dx, the sum over all processes
  Scoped_Timer B_dx_timer(timers, "B^T_dx");
  std::vector<Matrix> minus_B_dx(num_blocks);
  parallel_for(num_blocks, [&](const size_t index) {
    minus_B_dx[index] = Matrix(N, 1);
    Gemv(Orientation::TRANSPOSE, BigFloat(-1),
         sdp.free_var_matrix.blocks[index], dx.blocks[index], BigFloat(0),
         minus_B_dx[index]);
  });
  Matrix delta_p = Sum(minus_B_dx, N);
  delta_p += primal_residue_p;
  B_dx_timer.stop();

  Scoped_Timer Q_timer(timers, "solve_Q");
  const Matrix z = Q.solve(delta_p);
  const BigFloat delta_p_z = mpi::AllReduce(Dotu(delta_p, z), mpi::COMM_WORLD);
  AllReduce(delta_p, mpi::COMM_WORLD);
  Q_timer.stop();

  // delta_d = d - Tr(A_* dY) - B dy
  Scoped_Timer traces_timer(timers, "Tr(A_dY)");
  Block_Vector minus_d(solver.dual_residues), delta_d, B_z;
  minus_d *= BigFloat(-1);
  compute_schur_RHS(block_info, sdp, minus_d, dY, delta_d);
  traces_timer.stop();

  Scoped_Timer B_dy_timer(timers, "B_dy_and_B_z");
  B_z.blocks.resize(num_blocks);
  // B is large, so B dy and B z are computed together
  Matrix dy_z(N, 2);
  Copy(dy, View(dy_z, 0, 0, N, 1));
  Copy(z, View(dy_z, 0, 1, N, 1));
  parallel_for(num_blocks, [&](const size_t index) {
    const auto &B = sdp.free_var_matrix.blocks[index];
    const int64_t height = B.Height();
    Matrix sums(height, 2);
    Copy(delta_d.blocks[index], View(sums, 0, 0, height, 1));
    Zero(View(sums, 0, 1, height, 1));
    Gemv(Orientation::NORMAL, BigFloat(-1), B, dy_z, BigFloat(1), sums);
    Copy(LockedView(sums, 0, 0, height, 1), delta_d.blocks[index]);
    // -B z. Only its norm is used
    B_z.blocks[index] = Matrix(height, 1);
    Copy(LockedView(sums, 0, 1, height, 1), B_z.blocks[index]);
  });
  B_dy_timer.stop();
  const BigFloat max_dual_residue = delta_d.max_abs();

  Scoped_Timer L_timer(timers, "solve_L");
  lower_triangular_solve(schur_complement_cholesky, delta_d);
  lower_triangular_solve(schur_complement_cholesky, B_z);
  const BigFloat z_Q_z = dotu(B_z, B_z);
  // z = 0 only if delta_p is zero
  const BigFloat primal_squared
    = z_Q_z == BigFloat(0) ? BigFloat(0) : delta_p_z * delta_p_z / z_Q_z;
  return {primal_squared, dotu(delta_d, delta_d), MaxAbs(delta_p),
          max_dual_residue};
}
}
