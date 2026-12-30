#include "sdpb/sdpa_solve/Constraint_Matrix.hxx"

#include <catch2/catch_amalgamated.hpp>

namespace Sdpb::Sdpa
{
// Known non-diagonal triangular factors. Check against forward
// substitution on dense F followed by a dense right product.
TEST_CASE("SDPA transformed constraints", "[matrix]")
{
  constexpr int n = 5;
  Matrix L(n, n), L_Y(n, n), X(n, n);
  Zero(L);
  Zero(L_Y);
  for(int i = 0; i < n; ++i)
    for(int j = 0; j <= i; ++j)
      {
        L.Set(i, j, i == j ? i + 2 : j - 2);
        L_Y.Set(i, j, i == j ? 7 - i : i + j);
      }
  Gemm(NORMAL, TRANSPOSE, 1, L, L, 0, X);
  const Cholesky_Factor factor(X, Cholesky_Factor::Use::solve_and_inverse);
  Constraint_Matrix dense;
  for(int i = 0; i < n; ++i)
    for(int j = i; j < n; ++j)
      dense.push_back({i, j, 1 + i + j});
  const std::vector<Constraint_Matrix> cases{
    {}, {{2, 2, -8}}, {{0, 3, 7}, {3, 3, -4}}, dense};
  for(const auto &F : cases)
    {
      const auto P = initialize_P_column(factor, F, L_Y);
      std::vector<std::vector<BigFloat>> T(n, std::vector<BigFloat>(n));
      for(const auto &[r, c, value] : F)
        T.at(r).at(c) = T.at(c).at(r) = value;
      for(int i = 0; i < n; ++i)
        for(int j = 0; j < n; ++j)
          {
            auto &x = T.at(i).at(j);
            for(int k = 0; k < i; ++k)
              x -= L.Get(i, k) * T.at(k).at(j);
            x /= L.Get(i, i);
          }
      for(int j = 0; j < n; ++j)
        for(int i = 0; i < n; ++i)
          {
            BigFloat x(0);
            for(int k = 0; k < n; ++k)
              x += T.at(i).at(k) * L_Y.Get(k, j);
            CAPTURE(i, j, F.size(), x, P.Get(i, j));
            REQUIRE(Abs(P.Get(i, j) - x) < 1024 * limits::Epsilon<BigFloat>());
          }
    }
  REQUIRE_THROWS(initialize_P_column(factor, {{1, n, 1}}, L_Y));
}

// A residue conversion of F before multiplying by L_Y used to discard
// a term as large as the one retained.
TEST_CASE("SDPA columns of different scales", "[matrix]")
{
  Matrix X(4, 4), L_Y(4, 4);
  Zero(X);
  for(int i = 0; i < 4; ++i)
    X.Set(i, i, 1);
  L_Y = X;
  BigFloat a(1);
  a.gmp_float <<= 2 * gmp::Precision();
  L_Y.Set(0, 0, a);
  const Cholesky_Factor factor(X, Cholesky_Factor::Use::solve_and_inverse);
  const auto P
    = initialize_P_column(factor, {{0, 0, 1}, {0, 1, a}, {1, 1, a * a}}, L_Y);
  // Compare at the norm of the column used in the Gram product.
  // Its small component a is below working precision relative to a^2.
  const BigFloat expected = 2 * (a * a + a * a * a * a);
  REQUIRE(Abs(Dotu(P, P) / expected - 1) < 1024 * limits::Epsilon<BigFloat>());
  for(int j = 0; j < 2; ++j)
    REQUIRE(P.Get(1, j) == a * a);
}
}
