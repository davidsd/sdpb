#include "compute_search_direction.hxx"

namespace Sdpb
{
// Solve the Schur complement equation for dx, dy.
//
// - As inputs, dx and dy are the residues r_x and r_y on the
//   right-hand side of the Schur complement equation. r_y is the sum of
//   dy over all processes.
// - As outputs, dx and dy are overwritten with the solutions of the
//   Schur complement equation.
//
// The equation is solved using the block-decomposition described in
// the manual.
//
BigFloat solve_schur_complement_equation(
  const Schur_Complement_Cholesky &schur_complement_cholesky,
  const Block_Matrix &schur_off_diagonal, const Q_Cholesky &Q,
  Block_Vector &dx, Matrix &dy)
{
  // dx = L^{-1}.dx, where schur_complement = L L^T. L has its rows in the
  // order of schur_off_diagonal, not in that of dx. The two solves with L
  // change to that order and back.
  lower_triangular_solve(schur_complement_cholesky, dx);

  // dy -= schur_off_diagonal^T.dx
  const size_t num_blocks = schur_off_diagonal.blocks.size();
  std::vector<Matrix> dy_terms(num_blocks);
  parallel_for(num_blocks, [&](const size_t block) {
    dy_terms[block] = Matrix(Q.Height(), 1);
    Gemv(Orientation::TRANSPOSE, BigFloat(-1),
         schur_off_diagonal.blocks[block], dx.blocks[block], BigFloat(0),
         dy_terms[block]);
  });
  dy += Sum(dy_terms, Q.Height());

  // dy = Q^{-1}.dy, where Q.solve() first adds dy of all processes
  // |P dy|^2 = dy^T Q dy
  const BigFloat P_dy_squared = Q.solve_and_measure_squared_Q_norm(dy);

  // dx += schur_off_diagonal.dy
  parallel_for(num_blocks, [&](const size_t block) {
    Gemv(Orientation::NORMAL, BigFloat(1), schur_off_diagonal.blocks[block],
         dy, BigFloat(1), dx.blocks[block]);
  });

  const BigFloat Lt_dx_squared = dotu(dx, dx);

  // dx = L^{-T}.dx
  lower_triangular_transpose_solve(schur_complement_cholesky, dx);
  return Max(P_dy_squared, Lt_dx_squared);
}
}
