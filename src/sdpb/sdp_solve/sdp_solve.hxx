#pragma once

#include "Block_Info.hxx"
#include "SDP_Solver.hxx"
#include "Write_Solution.hxx"
#include "read_text_block.hxx"

namespace Sdpb
{
El::BigFloat dot(const Block_Vector &A, const Block_Vector &B);
}
