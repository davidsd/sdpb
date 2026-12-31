#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>
#include <optional>
#include <vector>

namespace Sdpb
{
struct SDP_Normalization
{
  std::vector<std::string> values;
  size_t eliminated;
};

// The exact decimals of the numbers. The component that y leaves out is the
// largest one (the first of them).
SDP_Normalization
make_normalization(const std::vector<BigFloat> &normalization);

SDP_Normalization
read_normalization_stream(std::istream &normalization_stream);

// normalization.json of an SDP (a directory or a zip archive),
// keeping the original decimals until the output precision is known
std::optional<SDP_Normalization>
read_normalization(const std::filesystem::path &sdp_path, Timers &timers);
}
