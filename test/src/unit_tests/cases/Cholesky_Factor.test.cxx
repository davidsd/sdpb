#include "sdpb/matrix/Cholesky_Factor.hxx"
#include "sdpb/matrix/Not_Positive_Definite.hxx"
#include "sdpb/matrix/Schur_Cholesky_Factor.hxx"
#include "sdpb/matrix/Staircase_Matrix.hxx"
#include "sdpb/matrix/kernels/factor_and_invert.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>

namespace Sdpb
{
TEST_CASE("Schur precision from the size and the vector check", "[matrix]")
{
  using namespace kernels;
  // At four solver words, a residual of order 2^-120 lacks 136 bits.
  // At five storage words request three more, unless the size estimate
  // already needs six. A zero residual needs no extra word.
  REQUIRE(needed_precision<5>(Inverse_Check{0, -120}, 4, 8).words == 8);
  REQUIRE(needed_precision<5>(Inverse_Check{64, -120}, 4, 8).words == 6);
  REQUIRE(needed_precision<5>(Inverse_Check{0, zero_exponent}, 4, 8).words
          == 5);

  // At order 8 the size estimate adds six bits. For s = 0, keep
  // 38 bits (two digits). For s = 64, keep 230 bits (ten digits).
  const Factor_Accuracy accuracy{32, 32};
  const auto good = needed_precision<3>(Factor_Check{0, true}, accuracy, 8);
  REQUIRE(good.words == 3);
  REQUIRE(good.product_digits == 2);
  const auto bad = needed_precision<3>(Factor_Check{0, false}, accuracy, 8);
  REQUIRE(bad.words == 4);
  REQUIRE(bad.product_digits == 14);
  const auto large = needed_precision<3>(Factor_Check{64, false}, accuracy, 8);
  REQUIRE(large.words == 4);
  REQUIRE(large.product_digits == 10);
}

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

// S_pq = Tr(F_p A^-1 F_q B) against the sums over all entries. The rows of A
// and B have very different sizes. The F_p are empty, sparse or dense. Both n
// and the number of F_p are more than are done at a time.
TEST_CASE("Traces of products with an inverse", "[matrix]")
{
  constexpr int n = 70, num_matrices = 40;
  std::mt19937 rng(11);
  std::uniform_real_distribution<double> d(-1, 1);
  std::uniform_int_distribution<int> pick(0, n - 1), exponent(-150, 150);
  const auto power_of_two = [](const int e) {
    BigFloat x(1);
    if(e >= 0)
      x.gmp_float <<= e;
    else
      x.gmp_float >>= -e;
    return x;
  };
  const auto multiply = [](const Matrix &A, const Matrix &B) {
    Matrix C(n, n);
    for(int i = 0; i < n; ++i)
      for(int j = 0; j < n; ++j)
        {
          BigFloat sum(0);
          for(int k = 0; k < n; ++k)
            if(B.Get(k, j).Sign() != 0)
              sum += A.Get(i, k) * B.Get(k, j);
          C.Set(i, j, sum);
        }
    return C;
  };
  // A = D L L^T D, where L has ones on the diagonal and c_i below them. So
  // L^-1(i, j) is a product of -c.
  Matrix L(n, n), L_transpose(n, n), L_inverse(n, n),
    L_inverse_transpose(n, n), K(n, n), K_transpose(n, n);
  for(auto *M : {&L, &L_transpose, &L_inverse, &L_inverse_transpose})
    Zero(*M);
  for(int j = 0; j < n; ++j)
    {
      const BigFloat size = power_of_two(exponent(rng));
      for(int i = 0; i < n; ++i)
        {
          K.Set(j, i, size * d(rng));
          K_transpose.Set(i, j, K.Get(j, i));
        }
    }
  std::vector<BigFloat> c(n), D(n);
  for(int i = 0; i < n; ++i)
    {
      c.at(i) = d(rng);
      D.at(i) = power_of_two(exponent(rng));
    }
  for(int j = 0; j < n; ++j)
    {
      BigFloat inverse(1);
      for(int i = j; i < n; ++i)
        {
          if(i > j)
            inverse *= -c.at(i);
          if(i <= j + 1)
            {
              L.Set(i, j, D.at(i) * (i == j ? BigFloat(1) : c.at(i)));
              L_transpose.Set(j, i, L.Get(i, j));
            }
          L_inverse.Set(i, j, inverse / D.at(j));
          L_inverse_transpose.Set(j, i, L_inverse.Get(i, j));
        }
    }
  const Matrix A = multiply(L, L_transpose), B = multiply(K, K_transpose),
               A_inverse = multiply(L_inverse_transpose, L_inverse);

  std::vector<std::vector<Sparse_Entry>> F(num_matrices);
  std::vector<Matrix> dense(num_matrices, Matrix(n, n));
  for(int p = 0; p < num_matrices; ++p)
    {
      Zero(dense.at(p));
      const auto add = [&](const int i, const int j) {
        if(dense.at(p).Get(i, j).Sign() != 0)
          return;
        // Of size 1 where A and B are
        const BigFloat value = d(rng) * D.at(i) / K.Get(j, j);
        F.at(p).push_back({i, j, value});
        dense.at(p).Set(i, j, value);
        dense.at(p).Set(j, i, value);
      };
      if(p % 10 == 3)
        for(int j = n - 1; j >= 0; --j)
          for(int i = 0; i <= j; ++i)
            add(i, j);
      else
        for(int k = 0; k < p % 7; ++k)
          {
            const auto [i, j] = std::minmax({pick(rng), pick(rng)});
            add(i, j);
          }
    }

  Matrix S(num_matrices, num_matrices);
  for(int p = 0; p < num_matrices; ++p)
    for(int q = 0; q < num_matrices; ++q)
      S.Set(p, q, 1);
  const Cholesky_Factor factor(
    A, Cholesky_Factor::Prepare::solves_and_step_length);
  factor.add_traces_and_estimate_lost_bits(F, B, S);
  // More parts than the groups of matrices, so one of them has nothing to do
  Matrix S_from_parts(num_matrices, num_matrices);
  for(int p = 0; p < num_matrices; ++p)
    for(int q = 0; q < num_matrices; ++q)
      S_from_parts.Set(p, q, 1);
  for(size_t part = 0; part < 3; ++part)
    factor.add_traces_and_estimate_lost_bits(F, B, S_from_parts, {part, 3});
  // Include dense earlier constraints, empty columns and a partial group.
  Matrix ranges(num_matrices, num_matrices);
  Zero(ranges);
  for(int first = 0; first < num_matrices; first += 13)
    {
      const int end = std::min(first + 13, num_matrices);
      for(size_t part = 0; part < 3; ++part)
        factor.add_traces_and_estimate_lost_bits(
          F, B, View(ranges, 0, first, end, end - first), {part, 3});
    }
  Matrix expected(num_matrices, num_matrices);
  for(int q = 0; q < num_matrices; ++q)
    {
      const Matrix U = multiply(multiply(A_inverse, dense.at(q)), B);
      for(int p = 0; p < num_matrices; ++p)
        {
          BigFloat sum(0);
          for(int i = 0; i < n; ++i)
            for(int j = 0; j < n; ++j)
              sum += dense.at(p).Get(i, j) * U.Get(j, i);
          expected.Set(p, q, sum);
        }
    }
  for(int p = 0; p < num_matrices; ++p)
    for(int q = 0; q < num_matrices; ++q)
      {
        CAPTURE(p, q, S.Get(p, q), expected.Get(p, q));
        if(p > q)
          REQUIRE(S.Get(p, q) == BigFloat(1));
        REQUIRE(S_from_parts.Get(p, q) == S.Get(p, q));
        if(p <= q)
          {
            const BigFloat tolerance
              = (1 << 20) * limits::Epsilon<BigFloat>()
                * (1 + Sqrt(expected.Get(p, p) * expected.Get(q, q)));
            REQUIRE(Abs(S.Get(p, q) - 1 - expected.Get(p, q)) <= tolerance);
            REQUIRE(Abs(ranges.Get(p, q) - expected.Get(p, q)) <= tolerance);
          }
        else
          REQUIRE(ranges.Get(p, q) == 0);
      }
}

// X = I, F = v v^T for v = (1, -1), Y v = delta v. Then
// Tr(F X^-1 F Y) = 4 delta. The entries are of order one in both units.
TEST_CASE("Traces report the bits lost to cancellation", "[matrix]")
{
  Matrix X(2, 2), Y(2, 2), S(1, 1);
  Zero(X);
  BigFloat delta(1);
  delta.gmp_float >>= 90;
  for(int i = 0; i < 2; ++i)
    {
      X.Set(i, i, 1);
      Y.Set(i, i, 1);
      Y.Set(i, 1 - i, 1 - delta);
    }
  const Cholesky_Factor factor(
    X, Cholesky_Factor::Prepare::solves_and_step_length);
  const std::vector<std::vector<Sparse_Entry>> F{
    {{0, 0, 1}, {0, 1, -1}, {1, 1, 1}}};
  Zero(S);
  const auto loss = factor.add_traces_and_estimate_lost_bits(F, Y, S);
  CAPTURE(loss, S.Get(0, 0));
  REQUIRE(loss >= 88);
  REQUIRE(loss < 110);
  REQUIRE(Abs(S.Get(0, 0) - 4 * delta) < limits::Epsilon<BigFloat>());
  Zero(S);
  const auto short_loss
    = factor.add_traces_and_estimate_lost_bits(F, Y, S, {0, 1}, 48);
  CAPTURE(short_loss, S.Get(0, 0));
  REQUIRE(short_loss >= 48);
  REQUIRE(Abs(S.Get(0, 0) - 4 * delta) > delta);
  Zero(S);
  const auto adequate_loss
    = factor.add_traces_and_estimate_lost_bits(F, Y, S, {0, 1}, 48 + loss);
  CAPTURE(adequate_loss, S.Get(0, 0));
  // The exact result is a power of two. Rounding to opposite sides
  // of it changes the exponent (and the estimate) by one.
  REQUIRE(std::abs(adequate_loss - loss) <= 1);
  REQUIRE(Abs(S.Get(0, 0) - 4 * delta) < delta * BigFloat("1e-12"));
}

// Sums of 2,485 positive terms. Nothing cancels, so a sum in floating point that
// isn't reduced in time is no longer exact.
TEST_CASE("Traces without cancellation", "[matrix]")
{
  constexpr int n = 70;
  Matrix one(n, n), S(2, 2);
  Zero(one);
  Zero(S);
  for(int i = 0; i < n; ++i)
    one.Set(i, i, 1);
  BigFloat value(1);
  value.gmp_float >>= 100;
  value = 2 - value;
  std::vector<Sparse_Entry> F;
  for(int j = 0; j < n; ++j)
    for(int i = 0; i <= j; ++i)
      F.push_back({i, j, value});
  Cholesky_Factor(one, Cholesky_Factor::Prepare::solves_and_step_length)
    .add_traces_and_estimate_lost_bits({F, F}, one, S);
  const BigFloat expected = n * n * value * value;
  for(int p = 0; p < 2; ++p)
    for(int q = p; q < 2; ++q)
      {
        CAPTURE(p, q, S.Get(p, q));
        REQUIRE(Abs(S.Get(p, q) / expected - 1)
                < 16 * limits::Epsilon<BigFloat>());
      }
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
  REQUIRE(factor.inverse_precision().has_value());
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

TEST_CASE("Schur products adapt to a smaller pivot", "[matrix]")
{
  // Put the two correlated rows in opposite halves so the small pivot
  // depends on a recursive product, even in a small test.
  constexpr int n = 50;
  Matrix S(n, n);
  Zero(S);
  ShiftDiagonal(S, 1);
  const Factor_Accuracy accuracy{32, 64};
  const Schur_Cholesky_Factor full(S);
  const Schur_Cholesky_Factor easy(S, std::nullopt, full.inverse_precision(),
                                   accuracy);
  REQUIRE(easy.inverse_precision().has_value());
  REQUIRE(easy.inverse_precision()->words == 3);
  REQUIRE(easy.inverse_precision()->product_digits == 3);
  REQUIRE(easy.num_retries() == 0);

  BigFloat pivot(1);
  pivot.gmp_float >>= 50;
  S.Set(n - 1, 0, 1);
  S.Set(0, n - 1, 1);
  S.Set(n - 1, n - 1, 1 + pivot * pivot);
  const Schur_Cholesky_Factor hard(S, std::nullopt, easy.inverse_precision(),
                                   accuracy);
  // First restore full products in three words. With a pivot of 2^-50,
  // the inverse then needs a fourth word (32 + 3 * 50 + 12 > 192).
  REQUIRE(hard.num_retries() == 2);
  REQUIRE(Abs(hard.get_L().Get(n - 1, n - 1) - pivot)
          < pivot * BigFloat("1e-10"));
  REQUIRE(hard.inverse_precision().has_value());
  REQUIRE(hard.inverse_precision()->words == 4);
  REQUIRE(hard.inverse_precision()->product_digits > 3);
  const Schur_Cholesky_Factor repeat(S, std::nullopt, hard.inverse_precision(),
                                     accuracy);
  REQUIRE(repeat.num_retries() == 0);
  REQUIRE(Abs(repeat.get_L().Get(n - 1, n - 1) - pivot)
          < pivot * BigFloat("1e-10"));
  S.Set(n - 1, n - 1, 0.5);
  REQUIRE_THROWS_AS(
    Schur_Cholesky_Factor(S, std::nullopt, easy.inverse_precision(), accuracy),
    Not_Positive_Definite);
}

TEST_CASE("Short Schur products preserve a Cauchy pivot", "[matrix]")
{
  // A Gram matrix of geometric series. The ratio of two Cauchy
  // determinants gives the last pivot independently of the solver.
  constexpr int n = 40;
  const auto x = [](int i) { return BigFloat(65504 - i) / 65536; };
  Matrix S(n, n);
  for(int j = 0; j < n; ++j)
    for(int i = 0; i < n; ++i)
      S.Set(i, j, 1 / (1 - x(i) * x(j)));
  const BigFloat last = x(n - 1);
  BigFloat square = 1 / (1 - last * last);
  for(int i = 0; i < n - 1; ++i)
    {
      const BigFloat ratio = (last - x(i)) / (1 - last * x(i));
      square *= ratio * ratio;
    }
  const Factor_Accuracy accuracy{32, 64};
  const Schur_Cholesky_Factor first(S, std::nullopt, std::nullopt, accuracy);
  REQUIRE(first.inverse_precision().has_value());
  const Schur_Cholesky_Factor next(S, std::nullopt, first.inverse_precision(),
                                   accuracy);
  REQUIRE(next.num_retries() == 0);
  const BigFloat pivot = next.get_L().Get(n - 1, n - 1);
  REQUIRE(Abs(pivot * pivot / square - 1) < BigFloat("2e-10"));
}

TEST_CASE("Size of an inverse across two diagonal blocks", "[matrix]")
{
  // On rows 0, 2, k and k+1 the Cholesky factor is
  //   a 0 0 0
  //   a t 0 0
  //   0 c 1 0
  //   0 0 1 t
  // with a^2 = 3/2. The last row of its inverse starts with
  // (-c, c) / t^2 on the first pair. Equal signs hide both entries.
  constexpr int n = 300, k = n - 2;
  Matrix S(n, n);
  Zero(S);
  ShiftDiagonal(S, 1);
  const BigFloat t = power_of_2(-50);
  const BigFloat c(0.5);
  S.Set(0, 0, 1.5);
  S.Set(2, 0, 1.5);
  S.Set(0, 2, 1.5);
  S.Set(2, 2, BigFloat(1.5) + t * t);
  S.Set(k, 2, c * t);
  S.Set(2, k, c * t);
  S.Set(k, k, 1 + c * c);
  S.Set(k + 1, k, 1);
  S.Set(k, k + 1, 1);
  S.Set(k + 1, k + 1, 1 + t * t);
  const Factor_Accuracy accuracy{32, 200};
  const Schur_Cholesky_Factor first(S, std::nullopt, std::nullopt, accuracy);
  REQUIRE(first.inverse_precision().has_value());
  const Schur_Cholesky_Factor next(S, std::nullopt, first.inverse_precision(),
                                   accuracy);
  Matrix x(n, 1);
  Zero(x);
  x.Set(0, 0, 1);
  next.lower_triangular_solve(x);
  const BigFloat exact
    = BigFloat(2) / 3 + (1 + c * c) / (t * t) + c * c / (t * t * t * t);
  REQUIRE(Abs(Dotu(x, x) / exact - 1) < power_of_2(-32));
}

TEST_CASE("Schur factorization with a large stored inverse", "[matrix]")
{
  // For S_ij = 2 sqrt(x_i x_j) / (x_i + x_j), x_i = 1.05^i, the
  // ratio of consecutive Cauchy determinants gives the last pivot
  // squared. The off-diagonal block uses a large inverse.
  constexpr int n = 96;
  std::vector<BigFloat> root(n), x(n);
  root[0] = x[0] = 1;
  const BigFloat ratio(std::sqrt(1.05));
  for(int i = 1; i < n; ++i)
    {
      root[i] = root[i - 1] * ratio;
      x[i] = root[i] * root[i];
    }
  Matrix S(n, n);
  for(int i = 0; i < n; ++i)
    for(int j = 0; j < n; ++j)
      S.Set(i, j, 2 * root[i] * root[j] / (x[i] + x[j]));
  BigFloat exact(1);
  for(int i = 0; i < n - 1; ++i)
    exact *= (x.back() - x[i]) / (x.back() + x[i]);
  const Factor_Accuracy accuracy{32, 200};
  const Schur_Cholesky_Factor first(S, std::nullopt, std::nullopt, accuracy);
  REQUIRE(first.inverse_precision().has_value());
  const Schur_Cholesky_Factor next(S, std::nullopt, first.inverse_precision(),
                                   accuracy);
  const BigFloat pivot = next.get_L().Get(n - 1, n - 1);
  REQUIRE(Abs(pivot / exact - 1) < power_of_2(-32));
}

TEST_CASE("Reconstruction in the off-diagonal inverse", "[matrix]")
{
  // Four rows are combinations of the preceding ones except for their
  // small diagonal. The first two make both factors of the off-diagonal
  // inverse large. Their errors can reach the last small pivot through
  // two more levels of the recursion. The exact factor of T T^T is T.
  constexpr int n = 100;
  Matrix T(n, n), S(n, n);
  Zero(T);
  for(int i = 0; i < n; ++i)
    {
      T.Set(i, i, 1);
      for(int j = 0; j < i; ++j)
        T.Set(i, j, BigFloat((i + 2 * j) % 9 - 4) / 64);
    }
  const BigFloat pivot = power_of_2(-85);
  for(const int i : {8, 18, 37, 75})
    {
      T.Set(i, i, pivot);
      for(int j = 0; j < i; ++j)
        {
          BigFloat entry(0);
          for(int k = j; k < i; ++k)
            entry += ((3 * k + i) % 11 - 5) * T.Get(k, j);
          T.Set(i, j, entry / 16);
        }
    }
  Gemm(Orientation::NORMAL, Orientation::TRANSPOSE, 1, T, T, 0, S);
  const Factor_Accuracy accuracy{33, 37};
  const Schur_Cholesky_Factor first(S, std::nullopt, std::nullopt, accuracy);
  REQUIRE(first.inverse_precision().has_value());
  const Schur_Cholesky_Factor next(S, std::nullopt, first.inverse_precision(),
                                   accuracy);
  REQUIRE(Abs(next.get_L().Get(75, 75) / pivot - 1) < power_of_2(-33));
}

TEST_CASE("Schur solve across odd diagonal blocks", "[matrix]")
{
  // Both halves require another split. For S = I + b b^t / 16 with b
  // all ones, the first i entries of L^-1 b have squared norm
  // b_i^t S_i^-1 b_i = 16 i / (16 + i), using the leading i rows.
  constexpr int n = 579;
  Matrix S(n, n), B(n, 1);
  const BigFloat entry = BigFloat(1) / 16;
  for(int j = 0; j < n; ++j)
    {
      B.Set(j, 0, 1);
      for(int i = 0; i < n; ++i)
        S.Set(i, j, entry);
    }
  ShiftDiagonal(S, 1);
  const Staircase_Matrix stairs(B);
  const Factor_Accuracy accuracy{32, 48};
  const Schur_Cholesky_Factor first(S, stairs.row_order(), std::nullopt,
                                    accuracy);
  REQUIRE(first.inverse_precision().has_value());
  const Schur_Cholesky_Factor next(S, stairs.row_order(),
                                   first.inverse_precision(), accuracy);
  REQUIRE(next.num_retries() == 0);
  const auto P = next.lower_triangular_solve(stairs);
  Matrix one(1, 1), result(n, 1);
  one.Set(0, 0, 1);
  Gemv(Orientation::NORMAL, BigFloat(1), P, one, BigFloat(0), result);
  for(int i = 0; i < n; ++i)
    {
      const auto x = result.Get(i, 0);
      REQUIRE(x > 0);
      REQUIRE(Abs(x * x * (16 + i) * (17 + i) - 256) < BigFloat("1e-10"));
    }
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
  REQUIRE(factor.inverse_precision().has_value());
  REQUIRE(factor.inverse_precision()->words == A.num_words() + 2);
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
  REQUIRE(balanced.inverse_precision().has_value());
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
  REQUIRE_FALSE(ill_conditioned.inverse_precision().has_value());
  REQUIRE(Abs(p * solve(ill_conditioned, B, 0).Get(n - 1, 0) - 1) < tolerance);
  REQUIRE(Abs(p * solve(ill_conditioned, B, 1).Get(n - 1, 0) + 1) < tolerance);
}
}

namespace Sdpb
{
TEST_CASE("Reasons in request.json", "[precision]")
{
  // Programs that read request.json rely on these words
  using R = Precision_Failure_Reason;
  REQUIRE(to_string(R::cholesky_X) == "cholesky_X");
  REQUIRE(to_string(R::cholesky_Y) == "cholesky_Y");
  REQUIRE(to_string(R::cholesky_schur) == "cholesky_schur");
  REQUIRE(to_string(R::cholesky_Q) == "cholesky_Q");
  REQUIRE(to_string(R::primal_jump) == "primal_jump");
  REQUIRE(to_string(R::dual_jump) == "dual_jump");
}

TEST_CASE("All processes distinguish a bad pivot from an error", "[matrix]")
{
  const int last = mpi::Size() - 1;
  bool correct_request = false;
  try
    {
      rethrow_on_all_processes("test pivot", [&] {
        if(mpi::Rank() == last)
          throw Higher_Precision_Needed(Precision_Failure_Reason::cholesky_X,
                                        0);
      });
    }
  catch(const Higher_Precision_Needed &e)
    {
      correct_request
        = e.failure.reason == Precision_Failure_Reason::cholesky_X
          && e.failure.block == 0;
    }
  REQUIRE(mpi::AllReduce(int(correct_request)) == mpi::Size());

  bool hard_failure = false;
  try
    {
      rethrow_on_all_processes("test pivot", [&] {
        if(mpi::Rank() == last)
          throw std::runtime_error("invalid matrix");
        throw Higher_Precision_Needed(Precision_Failure_Reason::cholesky_X, 1);
      });
    }
  catch(const std::runtime_error &e)
    {
      hard_failure
        = std::string(e.what()).find("invalid matrix") != std::string::npos;
    }
  REQUIRE(mpi::AllReduce(int(hard_failure)) == mpi::Size());
}
}
