#pragma once

// normalization.json's values as El::BigFloat at the current precision,
// parsed from their decimals: what read_normalization() returned before
// the z.txt fix (davidsd/sdpb#331), which made SDP::normalization a
// Boost_Float vector with all digits of the file, for z.txt only.
//
// The other uses of n do arithmetic at SDPB's precision (resident
// mode's family conversions and negate_normalization, the basis frame's
// map back, map_back_functional). They read it here, so that they stay bit
// for bit what they were (a Boost_Float rounded to a BigFloat is not always
// the BigFloat parsed from the same decimals).

#include "sdpb_util/assert.hxx"

#include <El.hpp>
#include <rapidjson/document.h>

#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <string>
#include <vector>

inline std::vector<El::BigFloat>
normalization_bigfloat_from_text(const std::string &text)
{
  rapidjson::Document doc;
  doc.Parse(text.c_str());
  ASSERT(!doc.HasParseError() && doc.IsObject()
           && doc.HasMember("normalization")
           && doc["normalization"].IsArray(),
         "cannot read a normalization.json");
  std::vector<El::BigFloat> n;
  for(const auto &v : doc["normalization"].GetArray())
    n.emplace_back(v.GetString());
  return n;
}

// From <sdp_dir>/normalization.json; nullopt if there is none
// (a directory SDP only: framed SDPs are directories)
inline std::optional<std::vector<El::BigFloat>>
read_normalization_bigfloat(const std::filesystem::path &sdp_dir)
{
  const auto path = sdp_dir / "normalization.json";
  if(!std::filesystem::is_directory(sdp_dir) || !std::filesystem::exists(path))
    return std::nullopt;
  std::ifstream is(path);
  const std::string text((std::istreambuf_iterator<char>(is)),
                         std::istreambuf_iterator<char>());
  ASSERT(is.good() || is.eof(), "cannot read ", path);
  return normalization_bigfloat_from_text(text);
}
