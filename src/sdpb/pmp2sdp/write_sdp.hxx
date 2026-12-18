#pragma once

#include "Block_File_Format.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>

namespace Sdpb
{
void write_sdp(const std::filesystem::path &output_path, const Output_SDP &sdp,
               const Polynomial_Matrix_Program &pmp,
               Block_File_Format block_file_format, bool zip, Timers &timers,
               Verbosity verbosity);
}
