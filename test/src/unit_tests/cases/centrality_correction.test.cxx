#include "sdpb/matrix/centrality_correction.hxx"
#include "sdpb/matrix/kernels/symmetric_eigenvectors.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

namespace Sdpb
{
namespace
{
Matrix
multiply(const Orientation orientation_A, const Matrix &A, const Matrix &B)
{
  Matrix C(A.Height(), B.Width());
  Gemm(orientation_A, Orientation::NORMAL, BigFloat(1), A, B, BigFloat(0), C);
  return C;
}

// V diagonal(d) V for the reflection V = 1 - 2 v v^T / |v|^2, v = (1, 2, ..., n)
Matrix with_eigenvalues(const std::vector<BigFloat> &d)
{
  const int64_t n = d.size();
  BigFloat squared_norm(0);
  for(int64_t i = 0; i < n; ++i)
    squared_norm += BigFloat((i + 1) * (i + 1));
  Matrix V(n, n), D(n, n);
  Zero(D);
  for(int64_t j = 0; j < n; ++j)
    {
      D.Set(j, j, d.at(j));
      for(int64_t i = 0; i < n; ++i)
        V.Set(i, j,
              BigFloat(i == j ? 1 : 0)
                - BigFloat(2 * (i + 1) * (j + 1)) / squared_norm);
    }
  return multiply(Orientation::NORMAL, V, multiply(Orientation::NORMAL, D, V));
}
}

TEST_CASE("Eigenvectors of a symmetric matrix of doubles", "[matrix]")
{
  // Odd and even, on one thread and on several
  for(const size_t n : {1, 2, 9, 150, 251})
    for(const double unit : {1.0, 1e5, 1e-200, 0.0})
      {
        CAPTURE(n, unit);
        // Eigenvalues from -1 to 1, two of them equal, and one far outside
        std::vector<double> A(n * n), eigenvalues(n), v(n);
        double squared_norm = 0;
        for(size_t i = 0; i < n; ++i)
          {
            eigenvalues[i] = std::cos(double(i));
            v[i] = 1 + double(i % 5);
            squared_norm += v[i] * v[i];
          }
        eigenvalues[n - 1] = 1000;
        if(n > 2)
          eigenvalues[1] = eigenvalues[0];
        // A = unit H diagonal(eigenvalues) H with the reflection H
        const auto H = [&](const size_t i, const size_t j) {
          return double(i == j) - 2 * v[i] * v[j] / squared_norm;
        };
        for(size_t j = 0; j < n; ++j)
          for(size_t i = 0; i < n; ++i)
            {
              for(size_t k = 0; k < n; ++k)
                A[i + n * j] += H(i, k) * eigenvalues[k] * H(k, j);
              A[i + n * j] *= unit;
            }

        auto [found, V] = kernels::symmetric_eigenvectors(n, A);
        const double size = 1 + 1000 * unit;
        // A sum, since std::max would pass over a NaN
        double squared_error = 0;
        for(size_t j = 0; j < n; ++j)
          for(size_t i = 0; i < n; ++i)
            {
              double A_ij = 0, product = 0;
              for(size_t k = 0; k < n; ++k)
                {
                  A_ij += V[i + n * k] * (found[k] / size) * V[j + n * k];
                  product += V[k + n * i] * V[k + n * j];
                }
              squared_error += std::pow(A_ij - A[i + n * j] / size, 2)
                               + std::pow(product - double(i == j), 2);
            }
        REQUIRE(std::sqrt(squared_error) < 1e-8);
        for(const double eigenvalue : found)
          REQUIRE(std::isfinite(eigenvalue));
        std::sort(found.begin(), found.end());
        std::sort(eigenvalues.begin(), eigenvalues.end());
        for(size_t i = 0; i < n; ++i)
          REQUIRE(std::fabs(found[i] - unit * eigenvalues[i]) <= 1e-9 * size);
      }
}

TEST_CASE("The centrality correction moves only outlying eigenvalues",
          "[matrix]")
{
  using Prepare = Cholesky_Factor::Prepare;
  struct Eigenvalue
  {
    const char *value, *change;
  };
  // Too small, inside of [1/10, 10], and too large. The last change is cut
  // off at -10.
  const std::vector<Eigenvalue> cases{
    {"0.001", "0.099"}, {"0.05", "0.05"}, {"0.2", "0"}, {"1", "0"},
    {"9", "0"},         {"15", "-5"},     {"40", "-10"}};
  const int64_t n = cases.size();
  const BigFloat mu("1e-20");
  std::vector<BigFloat> values, changes;
  for(const auto &[value, change] : cases)
    {
      values.push_back(mu * BigFloat(value));
      changes.push_back(BigFloat(change));
    }

  // X = L L^T with columns that shrink quickly, and
  // Y = L^-T W L^-1, so that L^-1 X Y L = W has the eigenvalues above
  Matrix L(n, n);
  Zero(L);
  BigFloat column_size(1);
  for(int64_t j = 0; j < n; ++j)
    {
      for(int64_t i = j; i < n; ++i)
        L.Set(i, j, column_size / BigFloat(1 + i - j));
      column_size /= BigFloat(1000);
    }
  Matrix X(n, n);
  Gemm(Orientation::NORMAL, Orientation::TRANSPOSE, BigFloat(1), L, L,
       BigFloat(0), X);
  const Cholesky_Factor X_cholesky(X, Prepare::solves_and_step_length);
  Matrix L_inverse(n, n);
  Zero(L_inverse);
  ShiftDiagonal(L_inverse, BigFloat(1));
  X_cholesky.lower_triangular_solve(L_inverse);
  Matrix Y = multiply(
    Orientation::TRANSPOSE, L_inverse,
    multiply(Orientation::NORMAL, with_eigenvalues(values), L_inverse));
  Symmetrize(Y);
  const Cholesky_Factor Y_cholesky(Y, Prepare::step_length);

  // L^T result L / mu, which is the change of the eigenvalues
  const auto change = [&](const Matrix &dX, const Matrix &dY,
                          const double primal, const double dual) {
    Matrix T
      = multiply(Orientation::TRANSPOSE, L,
                 multiply(Orientation::NORMAL,
                          centrality_correction(X_cholesky, Y_cholesky, dX, dY,
                                                mu, primal, dual)
                            .value(),
                          L));
    T *= 1 / mu;
    return T;
  };

  struct Step
  {
    const char *dX, *dY; // in units of X and Y
    double primal, dual;
  };
  // They multiply X Y by one
  for(const auto &[dX_over_X, dY_over_Y, primal, dual] : std::vector<Step>{
        {"0", "0", 1, 1}, {"-0.5", "1", 1, 1}, {"6", "-0.75", 0.5, 1}})
    {
      CAPTURE(dX_over_X, dY_over_Y);
      Matrix dX(X), dY(Y);
      dX *= BigFloat(dX_over_X);
      dY *= BigFloat(dY_over_Y);
      Matrix T = change(dX, dY, primal, dual);
      T -= with_eigenvalues(changes);
      // An error of 1e-16 in T that isn't symmetric would become larger than
      // one, since the condition number of L is about 1e18
      REQUIRE(MaxAbs(T) < BigFloat("1e-9"));
    }

  // A step that makes X Y ten times as large leaves only the smallest
  // eigenvalues where they may be
  Matrix dX(X), dY(Y);
  dX *= BigFloat(9);
  Zero(dY);
  Matrix T = change(dX, dY, 1, 1);
  std::vector<BigFloat> expected;
  for(const char *change_10 : {"0.09", "0", "0", "0", "-10", "-10", "-10"})
    expected.push_back(BigFloat(change_10));
  T -= with_eigenvalues(expected);
  REQUIRE(MaxAbs(T) < BigFloat("1e-9"));

  // Y = mu X^-1 has all eigenvalues at 1
  Matrix central = multiply(Orientation::TRANSPOSE, L_inverse, L_inverse);
  central *= mu;
  Symmetrize(central);
  Zero(dX);
  REQUIRE(!centrality_correction(
    X_cholesky, Cholesky_Factor(central, Prepare::step_length), dX, dY, mu, 1,
    1));

  // The step makes X zero. All eigenvalues are to be a tenth of mu
  dX = X;
  dX *= BigFloat(-1);
  T = change(dX, dY, 1, 1);
  T -= with_eigenvalues(std::vector<BigFloat>(n, BigFloat("0.1")));
  REQUIRE(MaxAbs(T) < BigFloat("1e-9"));

  // Eigenvalues up to 4e11, next to whose errors the smallest would be lost
  dX = X;
  dX *= BigFloat("1e10");
  REQUIRE(!centrality_correction(X_cholesky, Y_cholesky, dX, dY, mu,
                                 BigFloat(1), BigFloat(1)));

  // X + dX has entries that aren't sure to fit into a double
  dX = X;
  REQUIRE(!centrality_correction(X_cholesky, Y_cholesky, dX, dY, mu,
                                 BigFloat("1e400"), 1));

  const Matrix empty(0, 0);
  REQUIRE(!centrality_correction(
    Cholesky_Factor(empty, Prepare::solves_and_step_length),
    Cholesky_Factor(empty, Prepare::step_length), empty, empty, mu, 1, 1));
}
}
