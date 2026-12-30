#include "parse_generic.hxx"
#include "sdpb/pmp_read/PMP_Source.hxx"
#include "sdpb/sdpb_elemental/to_matrix.hxx"

#include <algorithm>
#include <iterator>

namespace Sdpb
{
// should_parse_matrix() accepts matrix index in file (starting from 0)
// and tells if this rank should parse the matrix of skip it.
const char *parse_matrices(
  const char *begin, const char *end,
  const std::function<bool(size_t matrix_index)> &should_parse_matrix,
  size_t &num_matrices, std::map<size_t, PMP_Block> &parsed_matrices)
{
  const auto open_brace(std::find(begin, end, '{'));
  if(open_brace == end)
    {
      SDPB_RUNTIME_ERROR("Could not find '{' to start array");
    }

  auto delimiter(open_brace);
  const std::vector<char> delimiters({',', '}'});
  int matrix_index = 0;
  parsed_matrices.clear();
  do
    {
      auto start_matrix(std::next(delimiter));
      // TODO fast-forward through matrices that we don't need
      PMP_Block block;
      auto end_matrix(parse_matrix(start_matrix, end, block));
      if(should_parse_matrix(matrix_index))
        {
          parsed_matrices.emplace(matrix_index, std::move(block));
        }
      ++matrix_index;

      delimiter = std::find_first_of(end_matrix, end, delimiters.begin(),
                                     delimiters.end());
      if(delimiter == end)
        {
          SDPB_RUNTIME_ERROR(
            "Missing '}' at end of array of PositiveMatrixWithPrefactor");
        }
  } while(*delimiter != '}');
  num_matrices = matrix_index;
  return std::next(delimiter);
}
}
