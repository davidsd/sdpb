#include "PMP_File_Parse_Result.hxx"

#include "sdpb_util/assert.hxx"
#include "sdpb_util/input_digits.hxx"

namespace fs = std::filesystem;

PMP_File_Parse_Result
read_json(const std::filesystem::path &input_path, int64_t max_num_poles,
          bool should_parse_objective, bool should_parse_normalization,
          const std::function<bool(size_t matrix_index)> &should_parse_matrix);

// A continuum part assembled from its plan v3 and the block stores (read_assemble/read_assemble.cxx), named
// by a part binding "<name>.bind3.json"
bool is_part_binding(const std::filesystem::path &path);
PMP_File_Parse_Result
read_assemble(const std::filesystem::path &input_path, int64_t max_num_poles,
              bool should_parse_objective, bool should_parse_normalization,
              const std::function<bool(size_t matrix_index)> &should_parse_matrix,
              const El::mpi::Comm &comm);

PMP_File_Parse_Result read_mathematica(
  const std::filesystem::path &input_path, int64_t max_num_poles,
  const std::function<bool(size_t matrix_index)> &should_parse_matrix);

PMP_File_Parse_Result
read_xml(const std::filesystem::path &input_file, int64_t max_num_poles,
         const std::function<bool(size_t matrix_index)> &should_parse_matrix);

PMP_File_Parse_Result PMP_File_Parse_Result::read(
  const fs::path &input_path, const int64_t max_num_poles,
  bool should_parse_objective, bool should_parse_normalization,
  const std::function<bool(size_t matrix_index)> &should_parse_matrix,
  const El::mpi::Comm &comm)
{
  PMP_File_Parse_Result result;
  // Sdpb cuts long decimal inputs of its SDP files to the working
  // precision (truncate_input_digits). A PMP is read in full, as pmp2sdp
  // reads it, so that sdpb's resident session (load_family, update_pmp)
  // converts it to the SDP that pmp2sdp writes.
  const input_digits::Full_Input_Digits_Scope full_input_digits;
  try
    {
      // Read

      if(is_part_binding(input_path))
        {
          result = read_assemble(input_path, max_num_poles,
                                 should_parse_objective,
                                 should_parse_normalization,
                                 should_parse_matrix, comm);
        }
      else if(input_path.extension() == ".json")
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
          RUNTIME_ERROR("Expected .json, .m, .xml or .bind3.json extension.");
        }

      // Validate

      validate(result);
    }
  catch(std::exception &e)
    {
      RUNTIME_ERROR("Error when parsing ", input_path, ": ", e.what());
    }
  return result;
}
void PMP_File_Parse_Result::validate(const PMP_File_Parse_Result &result)
{
  ASSERT(result.parsed_matrices.size() <= result.num_matrices,
         DEBUG_STRING(result.parsed_matrices.size()),
         DEBUG_STRING(result.num_matrices));

  for(auto &[index, matrix] : result.parsed_matrices)
    {
      ASSERT(index < result.num_matrices, DEBUG_STRING(index),
             DEBUG_STRING(result.num_matrices));
    }

  ASSERT(result.num_matrices > 0 || result.objective.has_value()
           || result.normalization.has_value(),
         "Nothing was read from input file.");
}