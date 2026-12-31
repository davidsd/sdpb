#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

namespace Sdpb
{
// Each error is the maximal absolute value of its residues.
// These functions are collective.

void compute_dual_residues_and_error(const Block_Info &block_info,
                                     const SDP &sdp, const Matrix &y,
                                     const Paired_Block_Diagonal_Matrix &A_Y,
                                     Block_Vector &dual_residues,
                                     BigFloat &dual_error, Timers &timers);

void compute_primal_residues_and_error_P_Ax_X(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &x,
  const Paired_Block_Diagonal_Matrix &X,
  Paired_Block_Diagonal_Matrix &primal_residues, BigFloat &primal_error_P,
  Timers &timers);

// The residue is the sum of primal_residue_p over all processes
void compute_primal_residues_and_error_p_b_Bx(const Block_Info &block_info,
                                              const SDP &sdp,
                                              const Block_Vector &x,
                                              Matrix &primal_residue_p,
                                              BigFloat &primal_error_p);
}
