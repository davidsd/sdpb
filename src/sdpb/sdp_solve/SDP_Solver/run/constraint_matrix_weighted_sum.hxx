#pragma once

#include "sdpb/sdp_solve/SDP_Solver.hxx"

namespace Sdpb
{
void constraint_matrix_weighted_sum(const Block_Info &block_info,
                                    const SDP &sdp, const Block_Vector &a,
                                    Paired_Block_Diagonal_Matrix &Result);
}
