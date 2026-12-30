#include "sdpb/matrix/Cholesky_Factor.hxx"
#include "sdpb/matrix/Not_Positive_Definite.hxx"
#include "sdpb/matrix/Schur_Cholesky_Factor.hxx"
#include "sdpb/matrix/Staircase_Matrix.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <numeric>

namespace Sdpb
{
TEST_CASE("Cholesky solves and the step length", "[matrix]")
{
  using Prepare = Cholesky_Factor::Prepare;
  const BigFloat zero(0), one(1), two(2);
  // L = [2 0; 1 1]. The solution of A x = [2 0]^T is [1 -1]^T.
  Matrix A(2, 2);
  A.Set(0, 0, BigFloat(4));
  A.Set(0, 1, two);
  A.Set(1, 0, two);
  A.Set(1, 1, two);
  Cholesky_Factor factor(A, Prepare::solves_and_step_length);
  const Schur_Cholesky_Factor schur_factor(A);
  REQUIRE(factor.get_L().Get(0, 1) == zero);
  Matrix B(2, 1);
  B.Set(0, 0, two);
  B.Set(1, 0, zero);
  Matrix x(B);
  factor.lower_triangular_solve(x);
  REQUIRE(x.Get(0, 0) == one);
  REQUIRE(x.Get(1, 0) == -one);
  schur_factor.lower_triangular_transpose_solve(x);
  REQUIRE(x.Get(0, 0) == one);
  REQUIRE(x.Get(1, 0) == -one);
  factor.cholesky_solve(B);
  const auto tolerance = limits::Epsilon<BigFloat>();
  REQUIRE(Abs(B.Get(0, 0) - one) < tolerance);
  REQUIRE(Abs(B.Get(1, 0) + one) < tolerance);

  // At gamma = 1/2 a perturbation much smaller than a double ulp
  // changes whether the full step is allowed. Equality is not above.
  const BigFloat gamma = one / two;
  for(int sign : {-1, 0, 1})
    {
      CAPTURE(sign);
      Matrix dM(A);
      dM *= BigFloat(sign) * BigFloat("1e-30") - gamma;
      const auto lambda = factor.step_limiting_eigenvalue(A, dM, gamma);
      REQUIRE(lambda.has_value() == (sign <= 0));
      if(lambda)
        REQUIRE(*lambda <= -gamma);
    }
  // Y's factor has no A^-1
  REQUIRE_THROWS(Cholesky_Factor(A, Prepare::step_length).cholesky_solve(B));
  // {1, 1} is no permutation
  REQUIRE_THROWS(Schur_Cholesky_Factor(A, std::vector<int64_t>{1, 1}));
  A.Set(0, 0, zero);
  REQUIRE_THROWS_AS(Schur_Cholesky_Factor(A), Not_Positive_Definite);
  REQUIRE_THROWS_AS(Cholesky_Factor(A, Prepare::step_length),
                    Not_Positive_Definite);
}

TEST_CASE("A Schur solve in permuted rows retains vector solves", "[matrix]")
{
  constexpr int n = 12;
  Matrix A(n, n), B(n, 1);
  Zero(A);
  std::vector<int64_t> order;
  for(int i = 0; i < n; ++i)
    {
      A.Set(i, i, BigFloat((i + 1) * (i + 1)));
      B.Set(i, 0, BigFloat(i + 1));
      order.push_back(n - 1 - i);
    }
  Schur_Cholesky_Factor factor(A, order);
  REQUIRE(factor.num_inverse_words().has_value());
  const auto bytes = get_heap_allocated_bytes(factor);
  factor.drop_inverse();
  REQUIRE(get_heap_allocated_bytes(factor) < bytes);
  factor.lower_triangular_solve(B);
  const auto tolerance = limits::Epsilon<BigFloat>();
  for(int i = 0; i < n; ++i)
    REQUIRE(Abs(B.Get(i, 0) - BigFloat(1)) < tolerance);
  factor.lower_triangular_transpose_solve(B);
  for(int i = 0; i < n; ++i)
    REQUIRE(Abs(B.Get(i, 0) * BigFloat(i + 1) - BigFloat(1)) < tolerance);
}

TEST_CASE("The inverse acts on equilibrated columns", "[matrix]")
{
  BigFloat scale(1);
  scale.gmp_float <<= 2048;
  Matrix A(2, 2), B(2, 2), v(2, 1);
  Zero(A);
  A.Set(0, 0, 1);
  A.Set(1, 1, scale * scale);
  for(int j = 0; j < 2; ++j)
    {
      B.Set(0, j, 1);
      B.Set(1, j, scale);
    }
  Copy(LockedView(B, 0, 0, 2, 1), v);
  Cholesky_Factor factor(A, Cholesky_Factor::Prepare::solves_and_step_length);
  Matrix full(B);
  factor.lower_triangular_solve(v);
  factor.lower_triangular_solve(B);
  factor.cholesky_solve(full);
  const BigFloat tolerance = 32 * limits::Epsilon<BigFloat>();
  for(int j = 0; j < 2; ++j)
    {
      for(int i = 0; i < 2; ++i)
        REQUIRE(Abs(B.Get(i, j) - v.Get(i, 0)) < tolerance);
      REQUIRE(Abs(full.Get(0, j) - 1) < tolerance);
      REQUIRE(Abs(full.Get(1, j) * scale - 1) < tolerance);
    }
  REQUIRE_THROWS(cholesky_condition_number(Matrix(1, 0)));
  A.Set(0, 0, 0);
  REQUIRE_THROWS(cholesky_condition_number(A));
}

TEST_CASE("A small pivot needs a second guard word", "[matrix]")
{
  Matrix A(12, 12);
  Zero(A);
  ShiftDiagonal(A, 1);
  BigFloat pivot(1);
  pivot.gmp_float >>= 96;
  A.Set(1, 0, 1);
  A.Set(0, 1, 1);
  A.Set(1, 1, 1 + pivot * pivot);
  const Schur_Cholesky_Factor factor(A);
  REQUIRE(factor.num_inverse_words() == A.num_words() + 2);
  REQUIRE(factor.get_L().Get(1, 1) == pivot);
  REQUIRE(factor.get_L().Get(0, 1) == BigFloat(0));
}

TEST_CASE("The step length survives loss of an off-diagonal entry", "[matrix]")
{
  // For dM = [0, 2t; 2t, t^2], the negative eigenvalue is
  // -8/(1+sqrt(1+16/t^2)). At this scale dropping 2t suggests a full
  // step, but the true step with gamma = 1/2 is 1/8 to working accuracy.
  BigFloat t(1);
  t.gmp_float <<= 4096;
  Matrix M(2, 2), dM(2, 2);
  Zero(M);
  ShiftDiagonal(M, 1);
  dM.Set(0, 0, 0);
  dM.Set(0, 1, 2 * t);
  dM.Set(1, 0, 2 * t);
  dM.Set(1, 1, t * t);
  for(auto prepare : {Cholesky_Factor::Prepare::solves_and_step_length,
                      Cholesky_Factor::Prepare::step_length})
    {
      const Cholesky_Factor factor(M, prepare);
      const auto value = factor.step_limiting_eigenvalue(M, dM, BigFloat(0.5));
      REQUIRE(value.has_value());
      CAPTURE(*value);
      REQUIRE(Abs(*value + 4) < BigFloat("4e-10"));
    }
}

TEST_CASE("Schur solves balance rows and substitute at the guard limit",
          "[matrix]")
{
  // Column j of L^-1 B
  const auto solve
    = [](const Schur_Cholesky_Factor &factor, const Matrix &B, const int j) {
        const Staircase_Matrix P
          = factor.lower_triangular_solve(Staircase_Matrix(B));
        Matrix unit_vector(B.Width(), 1), result(B.Height(), 1);
        Zero(unit_vector);
        unit_vector.Set(j, 0, 1);
        Gemv(Orientation::NORMAL, BigFloat(1), P, unit_vector, BigFloat(0),
             result);
        return result;
      };
  constexpr int n = 12;
  Matrix A(n, n), B(n, 2);
  Zero(A);
  ShiftDiagonal(A, 1);
  BigFloat t(1);
  t.gmp_float <<= 4096;
  A.Set(0, 0, t * t);
  for(int j = 0; j < 2; ++j)
    for(int i = 0; i < n; ++i)
      B.Set(i, j, i == 0 ? t : BigFloat(1));
  std::vector<int64_t> order(n); // that of B, which has no zeros
  std::iota(order.begin(), order.end(), 0);
  const Schur_Cholesky_Factor balanced(A, order);
  REQUIRE(balanced.num_inverse_words().has_value());
  const auto tolerance = 32 * limits::Epsilon<BigFloat>();
  for(int j = 0; j < 2; ++j)
    {
      const Matrix solution = solve(balanced, B, j);
      for(int i = 0; i < n; ++i)
        REQUIRE(Abs(solution.Get(i, 0) - 1) < tolerance);
    }

  // L has p on its diagonal and ones immediately below. Its inverse
  // contains p^-n, beyond the guard limit even after row scaling.
  // Forward substitution on the last unit vector only needs 1/p.
  BigFloat p(1);
  p.gmp_float >>= 8 * A.num_words();
  Zero(A);
  Zero(B);
  for(int i = 0; i < n; ++i)
    {
      A.Set(i, i, i == 0 ? p * p : 1 + p * p);
      if(i > 0)
        {
          A.Set(i, i - 1, p);
          A.Set(i - 1, i, p);
        }
    }
  B.Set(n - 1, 0, 1);
  B.Set(n - 1, 1, -1);
  const Schur_Cholesky_Factor ill_conditioned(A, order);
  REQUIRE_FALSE(ill_conditioned.num_inverse_words().has_value());
  REQUIRE(Abs(p * solve(ill_conditioned, B, 0).Get(n - 1, 0) - 1) < tolerance);
  REQUIRE(Abs(p * solve(ill_conditioned, B, 1).Get(n - 1, 0) + 1) < tolerance);
}
}
