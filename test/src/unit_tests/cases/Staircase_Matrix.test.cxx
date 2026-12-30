#include "sdpb/matrix/Schur_Cholesky_Factor.hxx"
#include "sdpb/matrix/Staircase_Matrix.hxx"

#include <catch2/catch_amalgamated.hpp>

namespace Sdpb
{
TEST_CASE("Compressed blocks keep missing columns and permuted rows",
          "[matrix]")
{
  // A tall block exercises multiplication by the inverse. The short
  // one uses substitution. Both have a zero row and missing columns.
  const BigFloat zero(0), one(1);
  const auto tolerance = limits::Epsilon<BigFloat>() * BigFloat(4096);
  for(int n : {5, 12})
    {
      CAPTURE(n);
      Matrix B(n, 7), S(n, n), x(7, 1), y(n, 1), z(7, 1);
      Zero(B);
      Zero(S);
      for(int j = 0; j < 7; ++j)
        x.Set(j, 0, BigFloat(j + 1));
      for(int i = 0; i < n; ++i)
        {
          S.Set(i, i, BigFloat(4));
          if(i + 1 < n)
            {
              B.Set(i, 1, BigFloat(i + 1));
              if(i % 2 == 0)
                B.Set(i, 5, BigFloat(-2));
            }
        }
      Staircase_Matrix compressed(B);
      REQUIRE(compressed.row_order().front() == n - 1);
      Gemv(Orientation::NORMAL, one, compressed, x, zero, y);
      const auto expected = [&](int i) {
        return i == n - 1 ? 0 : 2 * (i + 1) - (i % 2 == 0 ? 12 : 0);
      };
      for(int i = 0; i < n; ++i)
        REQUIRE(y.Get(i, 0) == BigFloat(expected(i)));
      Gemv(Orientation::TRANSPOSE, one, compressed, y, zero, z);
      for(int j = 0; j < 7; ++j)
        {
          BigFloat sum(0);
          for(int i = 0; i < n; ++i)
            sum += B.Get(i, j) * BigFloat(expected(i));
          REQUIRE(z.Get(j, 0) == sum);
        }
      const Schur_Cholesky_Factor factor(S, compressed.row_order());
      const auto P = factor.lower_triangular_solve(compressed);
      Gemv(Orientation::NORMAL, BigFloat(2), P, x, zero, y);
      for(int i = 0; i < n; ++i)
        {
          const int row = int(compressed.row_order().at(i));
          REQUIRE(Abs(y.Get(i, 0) - BigFloat(expected(row))) < tolerance);
        }
      REQUIRE_THROWS(
        Schur_Cholesky_Factor(S).lower_triangular_solve(compressed));
    }
}
}
