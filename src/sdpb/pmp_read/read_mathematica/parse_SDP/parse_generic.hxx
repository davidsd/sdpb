#pragma once

#include "sdpb/pmp/Polynomial_Vector_Matrix.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <iterator>

namespace Sdpb
{
const char *
parse_matrix(const char *begin, const char *end, int64_t max_num_poles,
             std::unique_ptr<Polynomial_Vector_Matrix> &matrix);

const char *
parse_polynomial(const char *begin, const char *end, Polynomial &polynomial);

inline const char *
parse_generic(const char *begin, const char *end, Polynomial &polynomial)
{ return parse_polynomial(begin, end, polynomial); }

inline const char *
parse_generic(const char *begin, const char *end, const int64_t max_num_poles,
              std::unique_ptr<Polynomial_Vector_Matrix> &matrix)
{ return parse_matrix(begin, end, max_num_poles, matrix); }

template <typename T>
const char *parse_generic(const char *begin, const char *end,
                          std::vector<T> &result_vector)
{
  const auto open_brace(std::find(begin, end, '{'));
  if(open_brace == end)
    {
      SDPB_RUNTIME_ERROR("Could not find '{' to start array");
    }

  auto delimiter(open_brace);
  const std::vector<char> delimiters({',', '}'});
  do
    {
      auto start_matrix(std::next(delimiter));
      result_vector.emplace_back();
      auto end_matrix(parse_generic(start_matrix, end, result_vector.back()));
      delimiter = std::find_first_of(end_matrix, end, delimiters.begin(),
                                     delimiters.end());
      if(delimiter == end)
        {
          SDPB_RUNTIME_ERROR("Missing '}' at end of array");
        }
  } while(*delimiter != '}');
  return std::next(delimiter);
}
}
