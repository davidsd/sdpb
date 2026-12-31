#pragma once

#include "sdpb/sdp_solve/Block_Info.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Vector.hxx"

namespace Sdpb
{
// Overwrite result with the sum of a[p] A_p.
void constraint_matrix_weighted_sum(const Block_Info &block_info,
                                    const std::vector<Matrix> &bilinear_bases,
                                    const Block_Vector &a,
                                    Paired_Block_Diagonal_Matrix &result);
}
