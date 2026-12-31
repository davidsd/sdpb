#pragma once

#include "SDP_Files.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>

namespace Sdpb
{
// Moves the files of the directory sdp, each compressed by gzip (without
// compression, for its CRC), to an uncompressed zip archive
void write_to_zip(const std::filesystem::path &zip_path,
                  const std::filesystem::path &sdp, Block_File_Format format,
                  const SDP_File_Sizes &sizes, Timers &timers);
}
