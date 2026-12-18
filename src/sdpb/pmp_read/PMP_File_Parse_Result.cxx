#include "PMP_File_Parse_Result.hxx"

#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

PMP_File_Parse_Result
read_json(const std::filesystem::path &input_path, int64_t max_num_poles,
          bool should_parse_objective, bool should_parse_normalization,
          const std::function<bool(size_t matrix_index)> &should_parse_matrix);

PMP_File_Parse_Result read_mathematica(
  const std::filesystem::path &input_path, int64_t max_num_poles,
  const std::function<bool(size_t matrix_index)> &should_parse_matrix);

PMP_File_Parse_Result
read_xml(const std::filesystem::path &input_file, int64_t max_num_poles,
         const std::function<bool(size_t matrix_index)> &should_parse_matrix);

PMP_File_Parse_Result PMP_File_Parse_Result::read(
  const fs::path &input_path, const int64_t max_num_poles,
  bool should_parse_objective, bool should_parse_normalization,
  const std::function<bool(size_t matrix_index)> &should_parse_matrix)
{
  PMP_File_Parse_Result result;
  try
    {
      // Read

      if(input_path.extension() == ".json")
        {
          result = read_json(input_path, max_num_poles, should_parse_objective,
                             should_parse_normalization, should_parse_matrix);
        }
      // TODO: use should_parse_objective and should_parse_normalization
      // also in read_mathematica() and read_xml()
      else if(input_path.extension() == ".m")
        {
          result
            = read_mathematica(input_path, max_num_poles, should_parse_matrix);
        }
      else if(input_path.extension() == ".xml")
        {
          result = read_xml(input_path, max_num_poles, should_parse_matrix);
        }
      else
        {
          SDPB_RUNTIME_ERROR("Expected .json, .m, or .xml extension.");
        }

      // Validate

      validate(result);
    }
  catch(std::exception &e)
    {
      SDPB_RUNTIME_ERROR("Error when parsing ", input_path, ": ", e.what());
    }
  return result;
}
void PMP_File_Parse_Result::validate(const PMP_File_Parse_Result &result)
{
  SDPB_ASSERT(result.parsed_matrices.size() <= result.num_matrices,
         SDPB_DEBUG_STRING(result.parsed_matrices.size()),
         SDPB_DEBUG_STRING(result.num_matrices));

  for(auto &[index, matrix] : result.parsed_matrices)
    {
      SDPB_ASSERT(index < result.num_matrices, SDPB_DEBUG_STRING(index),
             SDPB_DEBUG_STRING(result.num_matrices));
    }

  SDPB_ASSERT(result.num_matrices > 0 || result.objective.has_value()
           || result.normalization.has_value(),
         "Nothing was read from input file.");
}
}
