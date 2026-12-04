#include "sdp_solve/Block_Matrix/Flat_Block_Matrix.hxx"
#include "fixed_width_solve.hxx"
#include "sdp_solve/SDP_Solver/run/fixed_width_stages.hxx"
#include "sdp_solve/SDP_Solver/run/constraint_matrix_weighted_sum.hxx"
#include "sdp_solve/SDP_Solver/run/step/Q_Solve_Cache.hxx"
#include "sdpb_util/Timers/Timers.hxx"
#include "sdpb_util/assert.hxx"

// Compute the search direction (dx, dX, dy, dY) for the predictor and
// corrector phases.
//
// Inputs:
// - beta, the centering parameter
// - mu = Tr(X Y) / X.cols
// - correctorPhase: boolean indicating whether we're in the corrector
//   phase or predictor phase.
// Workspace (members of SDPSolver which are modified in-place but not
// used elsewhere):
// - Z, R
// Outputs (members of SDPSolver which are modified in-place):
// - dx, dX, dy, dY
//

void compute_schur_RHS(const Block_Info &block_info, const SDP &sdp,
                       const Block_Vector &dual_residues,
                       const Paired_Block_Diagonal_Matrix &Z,
                       Block_Vector &dx);

void solve_schur_complement_equation(
  const Flat_Block_Matrix &schur_complement_cholesky,
  const Flat_Block_Matrix &schur_off_diagonal, const Flat_Block &Q,
  Block_Vector &dx, Block_Vector &dy, Timers *timers,
  Q_Solve_Cache *q_solve_cache);

void compute_search_direction(
  const Block_Info &block_info, const SDP &sdp, const SDP_Solver &solver,
  const Paired_Block_Diagonal_Matrix &minus_XY,
  const Flat_Block_Matrix &schur_complement_cholesky,
  const Flat_Block_Matrix &schur_off_diagonal,
  const Paired_Block_Diagonal_Matrix &X_cholesky, const El::BigFloat &beta,
  const El::BigFloat &mu, const Block_Vector &primal_residue_p,
  const bool &is_corrector_phase, const Flat_Block &Q, Block_Vector &dx,
  Paired_Block_Diagonal_Matrix &dX, Block_Vector &dy,
  Paired_Block_Diagonal_Matrix &dY, Timers &timers,
  Q_Solve_Cache *q_solve_cache, const int fixed_width_limbs,
  const Paired_Block_Diagonal_Matrix *primal_residues_Y)
{
  // R = beta mu I - X Y (predictor phase)
  // R = beta mu I - X Y - dX dY (corrector phase)
  Paired_Block_Diagonal_Matrix R(minus_XY);
  if(is_corrector_phase)
    {
      // fixed_width_products: R - dX dY on fixed-width floats
      if(!Fixed_Width_Stages::minus_product(dX.blocks, dY.blocks, &R.blocks,
                                            R.blocks, &timers))
        scale_multiply_add(El::BigFloat(-1), dX, dY, El::BigFloat(1), R);
    }
  R.add_diagonal(beta * mu);

  // Z = Symmetrize(X^{-1} (PrimalResidues Y - R))
  Paired_Block_Diagonal_Matrix Z(solver.X);
  if(fixed_width_limbs > 0)
    {
      // fixed_width_search_direction: the same on fixed-width floats
      Fixed_Width_Solve::x_inv_ab_minus_c(
        X_cholesky.blocks, solver.primal_residues.blocks, solver.Y.blocks,
        R.blocks, 1, fixed_width_limbs, Z.blocks, &timers);
    }
  else
    {
      // PrimalResidues Y, formed once in step() for the predictor and the
      // corrector
      ASSERT(primal_residues_Y != nullptr);
      Z = *primal_residues_Y;
      Z -= R;
      cholesky_solve(X_cholesky, Z);
      Z.symmetrize();
    }

  // dx[p] = -dual_residues[p] - Tr(A_p Z)
  // dy[n] = dualObjective[n] - (FreeVarMatrix^T x)_n
  // fixed_width_constraint_sums: the same on fixed-width floats
  if(!Fixed_Width_Stages::schur_rhs(block_info, sdp, solver.dual_residues, Z,
                                    dx, &timers))
    compute_schur_RHS(block_info, sdp, solver.dual_residues, Z, dx);
  dy = primal_residue_p;

  // Solve for dx, dy in-place
  // Sub-timers of the Q solve only with the options that change it
  // (--qSolveRanks, --qSolveCache): the default profile stays as it was.
  const bool q_options
    = q_solve_cache != nullptr || Q.Grid() != El::Grid::Default();
  solve_schur_complement_equation(schur_complement_cholesky,
                                  schur_off_diagonal, Q, dx, dy,
                                  q_options ? &timers : nullptr,
                                  q_solve_cache);

  // dX = PrimalResidues + \sum_p A_p dx[p]
  // fixed_width_constraint_sums: both in one accumulation an entry
  if(!Fixed_Width_Stages::weighted_sum(block_info, sdp, dx,
                                       &solver.primal_residues, 1, dX,
                                       &timers))
    {
      constraint_matrix_weighted_sum(block_info, sdp, dx, dX);
      dX += solver.primal_residues;
    }

  // dY = Symmetrize(X^{-1} (R - dX Y))
  if(fixed_width_limbs > 0)
    {
      Fixed_Width_Solve::x_inv_ab_minus_c(X_cholesky.blocks, dX.blocks,
                                          solver.Y.blocks, R.blocks, -1,
                                          fixed_width_limbs, dY.blocks,
                                          &timers);
      return;
    }
  multiply(dX, solver.Y, dY);
  dY -= R;
  cholesky_solve(X_cholesky, dY);
  dY.symmetrize();
  dY *= El::BigFloat(-1);
}
