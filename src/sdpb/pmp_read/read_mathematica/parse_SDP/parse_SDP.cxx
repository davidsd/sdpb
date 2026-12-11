#include "parse_vector.hxx"
#include "parse_generic.hxx"
#include "sdpb/pmp/Polynomial_Vector_Matrix.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <iterator>
#include <optional>
#include <string>

namespace Sdpb
{
const char *parse_matrices(
  const char *begin, const char *end, int64_t max_num_poles,
  const std::function<bool(size_t)> &should_parse_current_matrix,
  size_t &num_matrices,
  std::map<size_t, Polynomial_Vector_Matrix> &parsed_matrices);

const char *
parse_SDP(const char *begin, const char *end,const int64_t max_num_poles,
          const std::function<bool(size_t matrix_index)> &should_parse_matrix,
          std::optional<std::vector<El::BigFloat>> &objectives,
          std::optional<std::vector<El::BigFloat>> &normalization,
          size_t &num_matrices,
          std::map<size_t, Polynomial_Vector_Matrix> &parsed_matrices)
{
  const std::string SDP_literal("SDP[");
  auto SDP_start(
    std::search(begin, end, SDP_literal.begin(), SDP_literal.end()));
  if(SDP_start == end)
    {
      SDPB_RUNTIME_ERROR("Could not find 'SDP['");
    }
  if(SDP_start != begin)
    {
      const char previous_char(*(SDP_start - 1));
      if(previous_char != ' ' && previous_char != '\t' && previous_char != '\n'
         && previous_char != '\r' && previous_char != ')')
        {
          SDPB_RUNTIME_ERROR("Invalid sequence: '"
                                   + (previous_char + SDP_literal)
                                   + "'.  Is this an SDP file?");
        }
    }

  std::vector<El::BigFloat> temp_vector;
  const char *end_objective(parse_vector(SDP_start, end, temp_vector));
  if(!temp_vector.empty())
    {
      objectives = std::move(temp_vector);
      temp_vector.clear();
    }

  const char *comma(std::find(end_objective, end, ','));
  if(comma == end)
    {
      SDPB_RUNTIME_ERROR("Missing comma after objective");
    }

  parse_vector(std::next(comma), end, temp_vector);
  if(!temp_vector.empty())
    {
      normalization = std::move(temp_vector);
      temp_vector.clear();
    }

  comma = std::find(end_objective, end, ',');
  if(comma == end)
    {
      SDPB_RUNTIME_ERROR("Missing comma after normalization");
    }

  const char *end_matrices(parse_matrices(std::next(comma), end, max_num_poles,
                                          should_parse_matrix, num_matrices,
                                          parsed_matrices));

  const auto close_bracket(std::find(end_matrices, end, ']'));
  if(close_bracket == end)
    {
      SDPB_RUNTIME_ERROR("Missing ']' at end of SDP");
    }
  return std::next(close_bracket);
}
}
