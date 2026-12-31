#pragma once

#include <filesystem>

// pmp2sdp replaces its output, and clears a temporary directory beside it.
// These functions decide what it may remove.

namespace Sdpb
{
// "sdp" for "sdp/" and "sdp/.": the output is removed and renamed by this
// name, which fails halfway for "sdp/."
std::filesystem::path without_trailing_separator(std::filesystem::path path);

// The directory where the SDP is written before it is renamed to output_path.
// Beside the output: "sdp_temp" also for "sdp/", never "sdp/_temp"
std::filesystem::path
temporary_directory(const std::filesystem::path &output_path);

// Throws unless the output and its temporary directory are new, empty, or an SDP
// or a part of one, as a stopped run leaves it. Neither may contain the current
// directory. Changes nothing.
// Removing an SDP then also removes other files that were put into it.
void check_output_can_be_replaced(const std::filesystem::path &output);
}
