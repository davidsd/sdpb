#include "combine_rows.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"

#include <optional>
#include <utility>

namespace Sdpb
{
namespace
{
// The binary exponent of the largest sum of |entries| of a row; none if all
// rows are zero
std::optional<long> size_log2(const Block_Rows &rows)
{
  Matrix ones(rows.B.Width(), 1), sums(rows.c);
  for(int64_t j = 0; j < ones.Height(); ++j)
    ones.Set(j, 0, 1);
  EntrywiseAbs(sums);
  rows.B.add_absolute_product(Orientation::NORMAL, ones, sums);
  return binary_exponent(MaxAbs(sums).gmp_float);
}
}

Combined_Rows combine_rows(const Block_Rows &rows, const Matrix &coefficients)
{
  const int64_t num_rows = rows.c.Height(), num_columns = rows.B.Width();
  SDPB_ASSERT_EQUAL(coefficients.Height(), num_rows,
                    "Expected a row of coefficients for each row of the block");
  SDPB_ASSERT_EQUAL(coefficients.Width(), num_rows);

  Block_Rows result{Matrix(num_rows, 1), {}};
  Gemv(Orientation::NORMAL, 1, coefficients, rows.c, 0, result.c);
  // A new row of B is B^T times its coefficients
  Matrix B(num_rows, num_columns), row_coefficients(num_rows, 1),
    row(num_columns, 1);
  for(int64_t p = 0; p < num_rows; ++p)
    {
      for(int64_t q = 0; q < num_rows; ++q)
        row_coefficients.Set(q, 0, coefficients.Get(p, q));
      Gemv(Orientation::TRANSPOSE, 1, rows.B, row_coefficients, 0, row);
      for(int64_t j = 0; j < num_columns; ++j)
        B.Set(p, j, row.Get(j, 0));
    }
  result.B = Staircase_Matrix(B);

  const auto old_size = size_log2(rows), new_size = size_log2(result);
  if(!old_size.has_value() || !new_size.has_value())
    return {std::move(result), 0};
  const int64_t scale_log2 = *old_size - *new_size;
  const auto scale = power_of_2(scale_log2);
  result.c *= scale;
  B *= scale;
  result.B = Staircase_Matrix(B);
  return {std::move(result), scale_log2};
}

Matrix c_minus_By(const Matrix &c, const Staircase_Matrix &B, const Matrix &y)
{
  Matrix result(c);
  Gemv(Orientation::NORMAL, -1, B, y, 1, result);
  return result;
}
}
