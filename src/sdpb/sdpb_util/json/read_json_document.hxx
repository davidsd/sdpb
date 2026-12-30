#pragma once

#include "sdpb/sdpb_util/assert.hxx"

#include <rapidjson/document.h>
#include <rapidjson/error/en.h>
#include <rapidjson/istreamwrapper.h>

#include <filesystem>
#include <fstream>
#include <istream>
#include <string>

// A whole JSON file as one document. All of these throw if the text is
// damaged, for example cut short, with its name and the place. A number reads
// back as exactly the double that was written. With
// rapidjson::kParseNumbersAsStringsFlag every number is a string instead.

namespace Sdpb
{
template <unsigned flags = rapidjson::kParseFullPrecisionFlag>
rapidjson::Document
read_json_document(std::istream &stream, const std::string &name)
{
  rapidjson::IStreamWrapper wrapper(stream);
  rapidjson::Document document;
  document.ParseStream<flags>(wrapper);
  SDPB_ASSERT(!stream.bad() && !document.HasParseError(), "Unable to parse ",
              name, ": ",
              rapidjson::GetParseError_En(document.GetParseError()),
              " offset=", document.GetErrorOffset());
  return document;
}

template <unsigned flags = rapidjson::kParseFullPrecisionFlag>
rapidjson::Document read_json_document(const std::filesystem::path &path)
{
  std::ifstream stream(path);
  SDPB_ASSERT(stream.good(), "Cannot open ", path);
  return read_json_document<flags>(stream, path.string());
}

inline rapidjson::Document
parse_json_document(const std::string &text, const std::string &name)
{
  rapidjson::Document document;
  document.Parse<rapidjson::kParseFullPrecisionFlag>(text.data(), text.size());
  SDPB_ASSERT(!document.HasParseError(), "Unable to parse ", name, ": ",
              rapidjson::GetParseError_En(document.GetParseError()),
              " offset=", document.GetErrorOffset());
  return document;
}
}
