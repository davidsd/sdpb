#pragma once

#include "sdpb/matrix/Q_Cholesky.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/Direction_Error.hxx"

namespace Sdpb
{
void compute_schur_RHS(const Block_Info &block_info, const SDP &sdp,
                       const Block_Vector &dual_residues,
                       const Paired_Block_Diagonal_Matrix &Z,
                       Block_Vector &dx);

// The result is the larger of |P dy|^2 and |L^T dx|^2, where S = L L^T and
// P = schur_off_diagonal, see Direction_Accuracy. Collective
BigFloat solve_schur_complement_equation(
  const Schur_Complement_Cholesky &schur_complement_cholesky,
  const Block_Matrix &schur_off_diagonal, const Q_Cholesky &Q,
  Block_Vector &dx, Matrix &dy);

// The result is that of solve_schur_complement_equation(). Collective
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
  Paired_Block_Diagonal_Matrix &dY);

struct Corrected_Direction
{
  Block_Vector dx;
  Paired_Block_Diagonal_Matrix dX;
  Matrix dy;
  Paired_Block_Diagonal_Matrix dY;
  // For the change of the direction, see solve_schur_complement_equation()
  BigFloat change_squared;
};

// The direction (dx, dX, dy, dY), changed so that Symmetrize(X^{-1} dX Y) + dY
// is larger by correction. The equations for the residues stay solved.
// Collective
Corrected_Direction correct_search_direction(
  const Block_Info &block_info, const SDP &sdp, const SDP_Solver &solver,
  const Schur_Complement_Cholesky &schur_complement_cholesky,
  const Block_Matrix &schur_off_diagonal,
  const Block_Diagonal_Cholesky &X_cholesky, const Q_Cholesky &Q,
  Paired_Block_Diagonal_Matrix correction, const Block_Vector &dx,
  const Paired_Block_Diagonal_Matrix &dX, const Matrix &dy,
  const Paired_Block_Diagonal_Matrix &dY);

// The error of (dx, dX, dy, dY), a solution of compute_search_direction() or
// correct_search_direction(), from the equations that it should solve.
// Collective
Direction_Error compute_direction_error(
  const Block_Info &block_info, const SDP &sdp, const SDP_Solver &solver,
  const Schur_Complement_Cholesky &schur_complement_cholesky,
  const Q_Cholesky &Q, const Matrix &primal_residue_p, const Block_Vector &dx,
  const Matrix &dy, const Paired_Block_Diagonal_Matrix &dY, Timers &timers);
}
