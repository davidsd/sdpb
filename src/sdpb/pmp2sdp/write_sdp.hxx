#pragma once

#include "Block_File_Format.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>

namespace Sdpb
{
// Writes the SDP of a whole program at once. pmp2sdp itself doesn't use this:
// it converts and writes one block after the other, see SDP_Block_Writer.hxx.
// For programs that use SDPB as a library.
void write_sdp(const std::filesystem::path &output_path, const Output_SDP &sdp,
               const Polynomial_Matrix_Program &pmp,
               Block_File_Format block_file_format, bool zip, Timers &timers,
               Verbosity verbosity);
}
