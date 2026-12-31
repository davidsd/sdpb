#include "sdpb/sdp_solve/SDP/combine_rows.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <vector>

namespace Sdpb
{
namespace
{
Matrix matrix(const std::vector<std::vector<double>> &rows)
{
  Matrix result(rows.size(), rows.at(0).size());
  for(size_t i = 0; i < rows.size(); ++i)
    for(size_t j = 0; j < rows[i].size(); ++j)
      result.Set(i, j, BigFloat(rows[i][j]));
  return result;
}
}

TEST_CASE("combine_rows")
{
  // The second row begins with a zero, for the staircase
  const Block_Rows rows{matrix({{4}, {8}, {12}}),
                        Staircase_Matrix(matrix({{4, 0}, {0, 1}, {-2, 0}}))};
  const auto y = matrix({{2}, {-1}});
  const auto values = c_minus_By(rows.c, rows.B, y);
  for(int p = 0; p < 3; ++p)
    CHECK(values.Get(p, 0) == BigFloat(std::vector<int>{-4, 9, 16}[p]));

  const auto coefficients = matrix({{0.5, 0, 0}, {0, -2, 1}, {0.25, 1, 0}});
  // All numbers are exact in binary
  const auto check = [&](const Matrix &T) {
    const auto [new_rows, scale_log2] = combine_rows(rows, T);
    const auto new_values = c_minus_By(new_rows.c, new_rows.B, y);
    for(int p = 0; p < 3; ++p)
      {
        CAPTURE(p);
        BigFloat expected = 0;
        for(int q = 0; q < 3; ++q)
          expected += T.Get(p, q) * values.Get(q, 0);
        CHECK(new_values.Get(p, 0) == expected * power_of_2(scale_log2));
      }
    return scale_log2;
  };
  // The largest sums of |entries| are 14 and 11
  CHECK(check(coefficients) == 0);

  auto large = coefficients;
  large *= power_of_2(100);
  CHECK(check(large) == -100);
  // The largest row that is left has the sum 4
  CHECK(check(matrix({{0.5, 0, 0}, {0, 0, 0}, {0, 0, 0}})) == 1);
  CHECK(check(matrix({{0, 0, 0}, {0, 0, 0}, {0, 0, 0}})) == 0);
  CHECK_THROWS(combine_rows(rows, matrix({{1}})));
  CHECK_THROWS(combine_rows(rows, matrix({{1, 0}, {0, 1}, {0, 0}})));
}
}
