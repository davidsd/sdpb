#include "sdpb/pmp_read/read_json/Json_PMP_Parser.hxx"
#include "sdpb/sdpb_util/json/parse_json.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

PMP_File_Parse_Result
read_json(const std::filesystem::path &input_path, const int64_t max_num_poles,
          const bool should_parse_objective,
          const bool should_parse_normalization,
          const std::function<bool(size_t matrix_index)> &should_parse_matrix)
{
  PMP_File_Parse_Result result;
  Json_PMP_Parser parser(
    max_num_poles, should_parse_objective, should_parse_normalization,
    should_parse_matrix,
    [&](PMP_File_Parse_Result &&value) { result = std::move(value); });

  parse_json(input_path, parser);
  return result;
}
}
