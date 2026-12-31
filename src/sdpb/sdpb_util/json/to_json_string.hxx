#pragma once

#include <rapidjson/stringbuffer.h>
#include <rapidjson/writer.h>

#include <string>

namespace Sdpb
{
// s as a JSON string, with its quotation marks
inline std::string to_json_string(const std::string &s)
{
  rapidjson::StringBuffer buffer;
  rapidjson::Writer<rapidjson::StringBuffer> writer(buffer);
  writer.String(s.data(), s.size());
  return buffer.GetString();
}
}
