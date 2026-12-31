#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <array>
#include <vector>

namespace Sdpb
{
void compute_dual_residues_and_error(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &y,
  const std::array<
    std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
    &A_Y,
  Block_Vector &dual_residues, El::BigFloat &dual_error, Timers &timers);

void compute_primal_residues_and_error_P_Ax_X(
  const Block_Info &block_info, const SDP &sdp, const Block_Vector &x,
  const Paired_Block_Diagonal_Matrix &X,
  Paired_Block_Diagonal_Matrix &primal_residues, El::BigFloat &primal_error_P,
  Timers &timers);

void compute_primal_residues_and_error_p_b_Bx(const Block_Info &block_info,
                                              const SDP &sdp,
                                              const Block_Vector &x,
                                              Block_Vector &primal_residue_p,
                                              El::BigFloat &primal_error_p);
}
