#include "compute_search_direction.hxx"
#include "../constraint_matrix_weighted_sum.hxx"

namespace Sdpb::Sdpa
{
namespace
{
// dx[p] = -dual_residues[i] - Tr(F_i Z)
// Each process has the traces with its own blocks. S.solve() adds dx of all
// processes, so only one of them includes dual_residues.
void compute_schur_RHS(const SDP &sdp, const Matrix &dual_residues,
                       const Block_Diagonal_Matrix &Z, Matrix &dx)
{
  dx = sdp.local_traces(Z);
  if(mpi::Rank() == 0)
    dx += dual_residues;
  dx *= BigFloat(-1);
}

// Solve:
// S_ij dx_j = - d_i - Tr(Z F_i)
// dx passed to this function already contains the RHS (computed in
// compute_schur_RHS)
BigFloat solve_schur_complement_equation(const Q_Cholesky &S, Matrix &dx)
{
  // dx = S^{-1}.dx, where S.solve() first adds dx of all processes
  return S.solve_and_measure_squared_Q_norm(dx);
}
}

// Compute the search direction (dx, dX, dy, dY) for the predictor and
// corrector phases.
//
// Inputs:
// - minus_XY = -X Y and PY = PrimalResidues Y
// - beta, the centering parameter
// - mu = Tr(X Y) / X.cols
// - correctorPhase: boolean indicating whether we're in the corrector
//   phase or predictor phase. The corrector phase reads dX and dY of the
//   predictor phase before it overwrites them.
// Workspace (members of SDPSolver which are modified in-place but not
// used elsewhere):
// - Z, R
// Outputs (members of SDP_Solver which are modified in-place):
// - dx, dX, dY
//
BigFloat compute_search_direction(
  const SDP &sdp, const SDP_Solver &solver,
  const Block_Diagonal_Matrix &minus_XY, const Block_Diagonal_Matrix &PY,
  const Block_Diagonal_Cholesky &X_cholesky, const BigFloat &beta,
  const BigFloat &mu, const bool &is_corrector_phase, const Q_Cholesky &S,
  Matrix &dx, Block_Diagonal_Matrix &dX, Block_Diagonal_Matrix &dY)
{
  // R = beta mu I - X Y (predictor phase)
  // R = beta mu I - X Y - dX dY (corrector phase)
  Block_Diagonal_Matrix R(minus_XY);
  if(is_corrector_phase)
    {
      scale_multiply_add(BigFloat(-1), dX, dY, BigFloat(1), R);
    }
  R.add_diagonal(beta * mu);

  // Z = Symmetrize(X^{-1} (PrimalResidues Y - R))
  Block_Diagonal_Matrix Z(PY);
  Z -= R;
  cholesky_solve(X_cholesky, Z);
  Z.symmetrize();

  // Solve
  // S_ij dx[j] = -dual_residues[i] - Tr(F_i Z)

  // Write RHS of the equation to dx
  compute_schur_RHS(sdp, solver.dual_residues, Z, dx);
  // Solve for dx in-place
  const auto Lt_dx_squared = solve_schur_complement_equation(S, dx);

  // dX = PrimalResidues + \sum_p F_p dx[p]
  constraint_matrix_weighted_sum(sdp, dx, dX);
  dX += solver.primal_residues;

  // dY = Symmetrize(X^{-1} (R - dX Y))
  multiply(dX, solver.Y, dY);
  dY -= R;
  cholesky_solve(X_cholesky, dY);
  dY.symmetrize();
  dY *= BigFloat(-1);
  return Lt_dx_squared;
}

// The equations are those of compute_search_direction() without residues, for
// the changes ddx, ddX, ddY. The new direction takes their place in memory
Corrected_Direction
correct_search_direction(const SDP &sdp, const SDP_Solver &solver,
                         const Block_Diagonal_Cholesky &X_cholesky,
                         const Q_Cholesky &S,
                         const Block_Diagonal_Matrix &correction,
                         const Matrix &dx, const Block_Diagonal_Matrix &dX,
                         const Block_Diagonal_Matrix &dY)
{
  // S_ij ddx[j] = -Tr(F_i Z), where Z = -correction
  Matrix ddx = sdp.local_traces(correction);
  const auto Lt_ddx_squared = solve_schur_complement_equation(S, ddx);

  // ddX = \sum_p F_p ddx[p]
  Block_Diagonal_Matrix ddX(dX), ddY(dY);
  constraint_matrix_weighted_sum(sdp, ddx, ddX);

  // ddY = correction - Symmetrize(X^{-1} ddX Y)
  multiply(ddX, solver.Y, ddY);
  cholesky_solve(X_cholesky, ddY);
  ddY.symmetrize();
  ddY -= correction;
  ddY *= BigFloat(-1);

  ddx += dx;
  ddX += dX;
  ddY += dY;
  return {std::move(ddx), std::move(ddX), std::move(ddY), Lt_ddx_squared};
}

Direction_Error
compute_direction_error(const SDP &sdp, const SDP_Solver &solver,
                        const Q_Cholesky &S, const Block_Diagonal_Matrix &dY,
                        Timers &timers)
{
  Scoped_Timer timer(timers, "directionError");
  // delta_d = d - Tr(F_* dY), the sum over all processes
  Scoped_Timer traces_timer(timers, "Tr(F_dY)");
  Matrix delta_d = sdp.local_traces(dY);
  delta_d *= BigFloat(-1);
  if(mpi::Rank() == 0)
    delta_d += solver.dual_residues;
  traces_timer.stop();

  Scoped_Timer S_timer(timers, "solve_S");
  // |L^{-1} delta_d|^2 = delta_d^T S^{-1} delta_d
  // Measure between the triangular solves. The dot product of the
  // residual with the solution can lose its sign through cancellation.
  Matrix rhs(delta_d);
  const BigFloat dual_squared = S.solve_and_measure_squared_Q_norm(rhs);
  AllReduce(delta_d, mpi::COMM_WORLD);
  return {0, dual_squared, 0, MaxAbs(delta_d)};
}
}
