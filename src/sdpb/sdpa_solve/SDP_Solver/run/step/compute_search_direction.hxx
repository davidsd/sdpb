#pragma once

#include "sdpb/sdpa_solve/SDP_Solver.hxx"

namespace Sdpb::Sdpa
{
// Collective.
void compute_search_direction(
  const SDP &sdp, const SDP_Solver &solver,
  const Block_Diagonal_Matrix &minus_XY, const Block_Diagonal_Matrix &PY,
  const Block_Diagonal_Cholesky &X_cholesky, const BigFloat &beta,
  const BigFloat &mu, const bool &is_corrector_phase, const Q_Cholesky &S,
  Matrix &dx, Block_Diagonal_Matrix &dX, Block_Diagonal_Matrix &dY);
}
