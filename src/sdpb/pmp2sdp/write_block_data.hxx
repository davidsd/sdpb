#pragma once

#include "Block_File_Format.hxx"
#include "Dual_Constraint_Group.hxx"

#include <gmpxx.h>

#include <ostream>

namespace Sdpb
{
// Writes block_data_XXX.bin or .json, with the numbers truncated to precision
// (in bits). GMP rounds a precision up to whole limbs: a binary file states
// the rounded one.
void write_block_data(std::ostream &output_stream,
                      const Dual_Constraint_Group &group,
                      Block_File_Format format, mp_bitcnt_t precision);
}
