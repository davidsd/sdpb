#include "../parse_generic.hxx"
#include "sdpb/sdpb_elemental/to_matrix.hxx"

#include <algorithm>
#include <iterator>
#include <string>

namespace Sdpb
{
const char *parse_damped_rational(const char *begin, const char *end,
                                  Damped_Rational &damped_rational);

// TODO fill matrix
const char *parse_matrix(const char *begin, const char *end, PMP_Block &block)
{
  const std::string matrix_literal("PositiveMatrixWithPrefactor[");
  auto matrix_start(
    std::search(begin, end, matrix_literal.begin(), matrix_literal.end()));
  if(matrix_start == end)
    {
      SDPB_RUNTIME_ERROR("Could not find '" + matrix_literal + "'");
    }

  Damped_Rational prefactor;
  auto start_damped_rational(std::next(matrix_start, matrix_literal.size()));
  auto end_damped_rational(
    parse_damped_rational(start_damped_rational, end, prefactor));

  auto comma(std::find(end_damped_rational, end, ','));
  if(comma == end)
    {
      SDPB_RUNTIME_ERROR("Missing comma after DampedRational");
    }

  std::vector<std::vector<Polynomial_Vector>> polynomials;
  const char *end_polynomials(
    parse_generic(std::next(comma), end, polynomials));

  const char *close_bracket(std::find(end_polynomials, end, ']'));
  if(close_bracket == end)
    {
      SDPB_RUNTIME_ERROR("Missing ']' at end of SDP");
    }

  block.polynomials = Simple_Matrix<Polynomial_Vector>(polynomials);
  block.prefactor = std::move(prefactor);
  return std::next(close_bracket);
}
}
