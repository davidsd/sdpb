#pragma once

#include "sdpb/matrix/Q_Cholesky.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/Higher_Precision_Needed.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <optional>
#include <vector>

namespace Sdpb
{
void compute_schur_complement(const Block_Info &block_info,
                              const Paired_Block_Diagonal_Matrix &A_X_inv,
                              const Paired_Block_Diagonal_Matrix &A_Y,
                              Block_Diagonal_Matrix &schur_complement,
                              Timers &timers);

// Releases the blocks of schur_complement.
// inverse_precision: see SDP_Solver.
// Collective, throws on all processes if a matrix is not positive definite.
void compute_Q(
  const Environment &env, const SDP &sdp, const Block_Info &block_info,
  Block_Diagonal_Matrix &schur_complement, Block_Matrix &schur_off_diagonal,
  Schur_Complement_Cholesky &schur_complement_cholesky,
  std::vector<std::optional<Inverse_Precision>> &inverse_precision,
  const std::optional<Factor_Accuracy> &accuracy, Q_Cholesky &Q,
  Timers &timers, Verbosity verbosity);

// Returns the failure if Q isn't positive definite with this accuracy. Then
// nothing else is valid. If a block of the Schur complement isn't, it throws
// Higher_Precision_Needed: that block has been computed with all bits.
// inverse_precision: see SDP_Solver.
// Collective
[[nodiscard]] std::optional<Precision_Failure>
initialize_schur_complement_solver(
  const Environment &env, const Block_Info &block_info, const SDP &sdp,
  const Paired_Block_Diagonal_Matrix &A_X_inv,
  const Paired_Block_Diagonal_Matrix &A_Y,
  const std::optional<Factor_Accuracy> &accuracy,
  Schur_Complement_Cholesky &schur_complement_cholesky,
  std::vector<std::optional<Inverse_Precision>> &inverse_precision,
  Block_Matrix &schur_off_diagonal, Q_Cholesky &Q, Timers &timers,
  Verbosity verbosity);
}
