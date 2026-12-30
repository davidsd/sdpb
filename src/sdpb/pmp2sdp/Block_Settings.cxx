#include "Block_Settings.hxx"

#include "Pmp2sdp_Parameters.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/read_json_document.hxx"

#include <rapidjson/stringbuffer.h>
#include <rapidjson/writer.h>

#include <set>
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

const rapidjson::Value *find(const rapidjson::Value &object, const char *name)
{
  const auto it = object.FindMember(name);
  return it == object.MemberEnd() ? nullptr : &it->value;
}

std::optional<int64_t>
read_integer(const rapidjson::Value &object, const char *name)
{
  const auto *value = find(object, name);
  if(value == nullptr)
    return std::nullopt;
  SDPB_ASSERT(value->IsInt64(), "control.json: settings.", name,
              " is not an integer");
  return value->GetInt64();
}
std::optional<std::string>
read_string(const rapidjson::Value &object, const char *name)
{
  const auto *value = find(object, name);
  if(value == nullptr)
    return std::nullopt;
  SDPB_ASSERT(value->IsString(), "control.json: settings.", name,
              " is not a string");
  return value->GetString();
}
template <class T>
const T &required(const std::optional<T> &value, const char *name)
{
  SDPB_ASSERT(value.has_value(), "control.json has no settings.", name);
  return value.value();
}
template <class T> T from_text(const std::string &text, const char *name)
{
  T result{};
  std::istringstream is(text);
  is >> result;
  SDPB_ASSERT(!is.fail(), "control.json: invalid settings.", name, ": ", text);
  return result;
}
// The names that to_json() writes
bool is_known(const std::string &name)
{
  static const std::set<std::string> names = {"precision",
                                              "pmp_precision",
                                              "max_num_poles",
                                              "output_format",
                                              "encoding_points",
                                              "encoding_points_file",
                                              "encoding_extra_precision",
                                              "working_basis_extra_precision"};
  return names.count(name) > 0;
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

std::optional<Block_Settings>
read_block_settings(const std::string &control_json)
{
  const auto control = parse_json_document(control_json, "control.json");
  SDPB_ASSERT(control.IsObject(), "Invalid control.json");
  const auto *object = find(control, "settings");
  if(object == nullptr)
    return std::nullopt;
  SDPB_ASSERT(object->IsObject(), "control.json: settings is not an object");
  // It may change what was written
  for(const auto &member : object->GetObject())
    SDPB_ASSERT(is_known(member.name.GetString()), "control.json: settings.",
                member.name.GetString(), " is not one of this pmp2sdp");

  Block_Settings result;
  result.precision = required(read_integer(*object, "precision"), "precision");
  result.pmp_precision = read_integer(*object, "pmp_precision");
  result.max_num_poles
    = required(read_integer(*object, "max_num_poles"), "max_num_poles");
  result.output_format = from_text<Block_File_Format>(
    required(read_string(*object, "output_format"), "output_format"),
    "output_format");
  result.encoding_points = from_text<Encoding_Points_Rule>(
    required(read_string(*object, "encoding_points"), "encoding_points"),
    "encoding_points");
  result.encoding_points_file = read_string(*object, "encoding_points_file");
  result.encoding_extra_precision
    = read_integer(*object, "encoding_extra_precision");
  result.working_basis_extra_precision
    = read_integer(*object, "working_basis_extra_precision");
  return result;
}

void check_same_settings(const Block_Settings &old_settings,
                         const Block_Settings &settings)
{
  const auto check_same = [](const auto &old_value, const auto &value,
                             const char *option) {
    SDPB_ASSERT(old_value == value,
                "--reuseSdp: the old SDP was written with another ", option);
  };
  check_same(old_settings.precision, settings.precision, "--precision");
  if(settings.pmp_precision)
    SDPB_ASSERT(old_settings.pmp_precision.has_value()
                  && *old_settings.pmp_precision <= *settings.pmp_precision,
                "--reuseSdp: old blocks were not checked with this "
                "--pmpPrecision or a stricter one");
  check_same(old_settings.max_num_poles, settings.max_num_poles,
             "--maxNumPoles");
  check_same(old_settings.output_format, settings.output_format,
             "--outputFormat");
  check_same(old_settings.encoding_points, settings.encoding_points,
             "--encodingPoints");
  check_same(old_settings.encoding_points_file, settings.encoding_points_file,
             "--encodingPointsFile");
  check_same(old_settings.encoding_extra_precision,
             settings.encoding_extra_precision, "--encodingExtraPrecision");
  SDPB_ASSERT(old_settings.has_working_basis()
                || !settings.has_working_basis(),
              "--reuseSdp: the old SDP has no working basis");
  check_same(old_settings.working_basis_extra_precision,
             settings.working_basis_extra_precision,
             "--workingBasisExtraPrecision");
}
}
