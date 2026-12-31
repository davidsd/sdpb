#pragma once

#include "sdpb/sdp_solve/Block_Info.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <vector>

namespace Sdpb
{
// The bilinear pairings A_X_inv and A_Y are symmetric matrices with the block
// sizes block_info.bilinear_pairing_block_sizes(). See SDP_Solver::run().

void compute_A_X_inv(const Block_Diagonal_Cholesky &X_cholesky,
                     const std::vector<Matrix> &bases_blocks,
                     Paired_Block_Diagonal_Matrix &A_X_inv);

void compute_A_Y(const Paired_Block_Diagonal_Matrix &Y,
                 const std::vector<Matrix> &bases_blocks,
                 Paired_Block_Diagonal_Matrix &A_Y);

// Y isn't const because it keeps its residues, for the products with Y on the
// right here and later in the same iteration. Its numbers don't change.
void compute_bilinear_pairings(const Block_Diagonal_Cholesky &X_cholesky,
                               Paired_Block_Diagonal_Matrix &Y,
                               const std::vector<Matrix> &bases_blocks,
                               Paired_Block_Diagonal_Matrix &A_X_inv,
                               Paired_Block_Diagonal_Matrix &A_Y,
                               Timers &timers);
}
