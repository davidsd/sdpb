#pragma once

#include "sdpb_util/Boost_Float.hxx"
#include "sdpb_util/Timers/Timers.hxx"

#include <filesystem>
#include <optional>
#include <string>
#include <vector>

// normalization.json of an SDP (a directory or a zip archive),
// at the precision of its decimals (at least SDPB's precision)
std::optional<std::vector<Boost_Float>>
read_normalization(const std::filesystem::path &sdp_path, Timers &timers);

// The same, from the text of a normalization.json (resident mode keeps the
// file's text)
std::vector<Boost_Float> read_normalization_text(const std::string &text);
