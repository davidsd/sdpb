#include "compute_search_direction.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/constraint_matrix_weighted_sum.hxx"

namespace Sdpb
{
// Compute the search direction (dx, dX, dy, dY) for the predictor and
// corrector phases.
//
// Inputs:
// - beta, the centering parameter
// - mu = Tr(X Y) / X.cols
// - PY = PrimalResidues Y, the same in both phases
// - correctorPhase: boolean indicating whether we're in the corrector
//   phase or predictor phase.
// Workspace (members of SDPSolver which are modified in-place but not
// used elsewhere):
// - Z, R
// Outputs (members of SDPSolver which are modified in-place):
// - dx, dX, dy, dY
//

BigFloat compute_search_direction(
  const Block_Info &block_info, const SDP &sdp, const SDP_Solver &solver,
  const Paired_Block_Diagonal_Matrix &minus_XY,
  const Paired_Block_Diagonal_Matrix &PY,
  const Schur_Complement_Cholesky &schur_complement_cholesky,
  const Block_Matrix &schur_off_diagonal,
  const Block_Diagonal_Cholesky &X_cholesky, const BigFloat &beta,
  const BigFloat &mu, const Matrix &primal_residue_p,
  const bool &is_corrector_phase, const Q_Cholesky &Q, Block_Vector &dx,
  Paired_Block_Diagonal_Matrix &dX, Matrix &dy,
  Paired_Block_Diagonal_Matrix &dY)
{
  // R = beta mu I - X Y (predictor phase)
  // R = beta mu I - X Y - dX dY (corrector phase)
  Paired_Block_Diagonal_Matrix R(minus_XY);
  if(is_corrector_phase)
    {
      scale_multiply_add(BigFloat(-1), dX, dY, BigFloat(1), R);
    }
  R.add_diagonal(beta * mu);

  // Z = Symmetrize(X^{-1} (PrimalResidues Y - R))
  Paired_Block_Diagonal_Matrix Z(PY);
  Z -= R;
  cholesky_solve(X_cholesky, Z);
  Z.symmetrize();

  // dx[p] = -dual_residues[p] - Tr(A_p Z)
  // dy[n] = dualObjective[n] - (FreeVarMatrix^T x)_n
  compute_schur_RHS(block_info, sdp, solver.dual_residues, Z, dx);
  dy = primal_residue_p;

  // Solve for dx, dy in-place
  const auto size_squared = solve_schur_complement_equation(
    schur_complement_cholesky, schur_off_diagonal, Q, dx, dy);

  // dX = PrimalResidues + \sum_p A_p dx[p]
  constraint_matrix_weighted_sum(block_info, sdp.bilinear_bases, dx, dX);
  dX += solver.primal_residues;

  // dY = Symmetrize(X^{-1} (R - dX Y))
  multiply(dX, solver.Y, dY);
  dY -= R;
  cholesky_solve(X_cholesky, dY);
  dY.symmetrize();
  dY *= BigFloat(-1);
  return size_squared;
}

// The equations are those of compute_search_direction() without residues, for
// the changes ddx, ddX, ddy, ddY. The new direction takes their place in memory
Corrected_Direction correct_search_direction(
  const Block_Info &block_info, const SDP &sdp, const SDP_Solver &solver,
  const Schur_Complement_Cholesky &schur_complement_cholesky,
  const Block_Matrix &schur_off_diagonal,
  const Block_Diagonal_Cholesky &X_cholesky, const Q_Cholesky &Q,
  Paired_Block_Diagonal_Matrix correction, const Block_Vector &dx,
  const Paired_Block_Diagonal_Matrix &dX, const Matrix &dy,
  const Paired_Block_Diagonal_Matrix &dY)
{
  Paired_Block_Diagonal_Matrix &Z = correction;
  Z *= BigFloat(-1);

  // ddx[p] = -Tr(A_p Z), ddy = 0
  Block_Vector no_residues(dx), ddx;
  no_residues.set_zero();
  compute_schur_RHS(block_info, sdp, no_residues, Z, ddx);
  Matrix ddy(dy.Height(), dy.Width());
  Zero(ddy);

  // Solve for ddx, ddy in-place
  const auto change_squared = solve_schur_complement_equation(
    schur_complement_cholesky, schur_off_diagonal, Q, ddx, ddy);

  // ddX = \sum_p A_p ddx[p]
  Paired_Block_Diagonal_Matrix ddX(dX), ddY(dY);
  constraint_matrix_weighted_sum(block_info, sdp.bilinear_bases, ddx, ddX);

  // ddY = correction - Symmetrize(X^{-1} ddX Y)
  multiply(ddX, solver.Y, ddY);
  cholesky_solve(X_cholesky, ddY);
  ddY.symmetrize();
  ddY += Z;
  ddY *= BigFloat(-1);

  ddx += dx;
  ddX += dX;
  ddy += dy;
  ddY += dY;
  return {std::move(ddx), std::move(ddX), std::move(ddy), std::move(ddY),
          change_squared};
}
}
