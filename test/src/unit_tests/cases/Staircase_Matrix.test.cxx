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
      // Two columns at once give the same bits as one at a time. The second is
      // minus three times the first
      Matrix two_x(7, 2), two_y(n, 2), two_z(7, 2);
      for(int j = 0; j < 7; ++j)
        for(const int column : {0, 1})
          two_x.Set(j, column, x.Get(j, 0) * (column == 0 ? 1 : -3));
      Gemv(Orientation::NORMAL, one, compressed, two_x, zero, two_y);
      Gemv(Orientation::TRANSPOSE, one, compressed, two_y, zero, two_z);
      for(const int column : {0, 1})
        {
          const BigFloat factor(column == 0 ? 1 : -3);
          for(int i = 0; i < n; ++i)
            REQUIRE(two_y.Get(i, column) == factor * y.Get(i, 0));
          for(int j = 0; j < 7; ++j)
            REQUIRE(two_z.Get(j, column) == factor * z.Get(j, 0));
        }
      Matrix magnitudes(y);
      EntrywiseAbs(magnitudes);
      compressed.add_absolute_product(Orientation::NORMAL, x, magnitudes);
      for(int i = 0; i < n; ++i)
        {
          const int sum = i == n - 1 ? 0 : 2 * (i + 1) + (i % 2 == 0 ? 12 : 0);
          REQUIRE(magnitudes.Get(i, 0)
                  == BigFloat(std::abs(expected(i)) + sum));
        }
      Zero(z);
      compressed.add_absolute_product(Orientation::TRANSPOSE, y, z);
      for(int j = 0; j < 7; ++j)
        {
          BigFloat sum(0);
          for(int i = 0; i < n; ++i)
            sum += Abs(B.Get(i, j) * BigFloat(expected(i)));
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

TEST_CASE("Forward product across partial row and column panels", "[matrix]")
{
  constexpr int height = 131, width = 151;
  Matrix B(height, width), x(width, 1), y(height, 1);
  for(int j = 0; j < width; ++j)
    {
      x.Set(j, 0, BigFloat(j - 17));
      for(int i = 0; i < height; ++i)
        {
          const bool missing = j % 13 == 0 || (53 * i) % height < j / 2;
          B.Set(i, j, BigFloat(missing ? 0 : (i + 3 * j) % 23 - 11));
        }
    }
  for(int i = 0; i < height; ++i)
    y.Set(i, 0, BigFloat(i));
  Gemv(Orientation::NORMAL, BigFloat(-3), Staircase_Matrix(B), x, BigFloat(2),
       y);
  for(int i = 0; i < height; ++i)
    {
      BigFloat expected(2 * i);
      for(int j = 0; j < width; ++j)
        expected -= 3 * B.Get(i, j) * x.Get(j, 0);
      REQUIRE(y.Get(i, 0) == expected);
    }
}
}
