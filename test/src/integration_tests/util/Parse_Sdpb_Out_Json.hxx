#pragma once

#include "Float.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>

#include <boost/core/noncopyable.hpp>

#include <filesystem>
#include <fstream>
#include <map>
#include <string>

namespace Sdpb
{
namespace fs = std::filesystem;

// out.json produced by SDPB.
// terminate_reason and float_map hold the same values as Parse_Sdpb_Out_Txt
// (the message, and the BigFloat fields under the same keys).
struct Parse_Sdpb_Out_Json : boost::noncopyable
{
  std::string terminate_reason;
  std::string terminate_reason_name;
  std::map<std::string, Float> float_map;
  rapidjson::Document document;

  explicit Parse_Sdpb_Out_Json(const fs::path &path)
  {
    CAPTURE(path);
    REQUIRE(is_regular_file(path));
    std::ifstream is(path);
    rapidjson::IStreamWrapper wrapper(is);
    document.ParseStream(wrapper);
    REQUIRE(!document.HasParseError());
    REQUIRE(document.IsObject());

    terminate_reason = get_string("terminateMessage");
    terminate_reason_name = get_string("terminateReason");
    for(const std::string key : {"primalObjective", "dualObjective",
                                 "dualityGap", "primalError", "dualError"})
      float_map[key] = Float(get_string(key));
  }

  std::string get_string(const std::string &key) const
  {
    CAPTURE(key);
    REQUIRE(document.HasMember(key.c_str()));
    REQUIRE(document[key.c_str()].IsString());
    return document[key.c_str()].GetString();
  }
};
}
