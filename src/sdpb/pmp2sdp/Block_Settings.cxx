#include "Block_Settings.hxx"

#include "Pmp2sdp_Parameters.hxx"

#include <rapidjson/stringbuffer.h>
#include <rapidjson/writer.h>

#include <sstream>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
template <class T> std::string to_text(const T &value)
{
  std::ostringstream os;
  os << value;
  return os.str();
}
}

Block_Settings::Block_Settings(const Pmp2sdp_Parameters &parameters)
    : precision(parameters.precision),
      pmp_precision(parameters.pmp_precision),
      max_num_poles(parameters.max_num_poles),
      output_format(parameters.output_format),
      encoding_points(parameters.encoding_points)
{
  if(parameters.has_encoding_points())
    encoding_extra_precision = parameters.encoding_extra_precision;
  if(encoding_points == Encoding_Points_Rule::file)
    encoding_points_file
      = fs::weakly_canonical(fs::absolute(parameters.encoding_points_file))
          .string();
  if(parameters.has_working_basis())
    working_basis_extra_precision = parameters.working_basis_extra_precision;
}

std::string to_json(const Block_Settings &settings)
{
  rapidjson::StringBuffer buffer;
  rapidjson::Writer<rapidjson::StringBuffer> writer(buffer);
  const auto write_integer = [&](const char *name, const int64_t value) {
    writer.Key(name);
    writer.Int64(value);
  };
  const auto write_string = [&](const char *name, const std::string &value) {
    writer.Key(name);
    writer.String(value.c_str(), value.size());
  };
  writer.StartObject();
  write_integer("precision", settings.precision);
  if(settings.pmp_precision)
    write_integer("pmp_precision", *settings.pmp_precision);
  write_integer("max_num_poles", settings.max_num_poles);
  write_string("output_format", to_text(settings.output_format));
  write_string("encoding_points", to_text(settings.encoding_points));
  if(settings.encoding_points_file)
    write_string("encoding_points_file", *settings.encoding_points_file);
  if(settings.encoding_extra_precision)
    write_integer("encoding_extra_precision",
                  *settings.encoding_extra_precision);
  if(settings.working_basis_extra_precision)
    write_integer("working_basis_extra_precision",
                  *settings.working_basis_extra_precision);
  writer.EndObject();
  return buffer.GetString();
}
}
