#pragma once

#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>

namespace Sdpb
{
// Files block_data_*.json or .bin of the blocks of this process.
void read_block_data(const std::filesystem::path &sdp_path,
                     const Block_Info &block_info, SDP &sdp, Timers &timers);
// The same from a source, one block after the other
void read_block_data(const SDP_Source &source, const Block_Info &block_info,
                     SDP &sdp, Timers &timers);
}
