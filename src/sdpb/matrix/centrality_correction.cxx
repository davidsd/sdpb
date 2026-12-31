#include "sdpb/matrix/centrality_correction.hxx"

#include "sdpb/matrix/kernels/Matrix_Access.hxx"
#include "sdpb/matrix/kernels/step_limiting_eigenvalue.hxx"
#include "sdpb/matrix/kernels/symmetric_eigenvectors.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"
#include "sdpb/matrix/with_words.hxx"

#include <algorithm>
#include <cmath>
#include <vector>

namespace Sdpb
{
using kernels::Array_View;
using kernels::Fixed_Float;
using kernels::Matrix_Access;

namespace
{
// An n x n matrix, column-major. The matrices below are of order one, and what
// follows from them only has to be right to a few digits: it chooses a
// direction, and doesn't decide whether X and Y stay positive.
using Doubles = std::vector<double>;

template <int W> Doubles to_doubles(const Array_View<const Fixed_Float<W>> &A)
{
  Doubles result(A.height * A.width);
  for(size_t j = 0; j < A.width; ++j)
    for(size_t i = 0; i < A.height; ++i)
      result[i + A.height * j] = kernels::to_double(A(i, j));
  return result;
}

// A B or A B^T
Doubles multiply(const size_t n, const Doubles &A, const Doubles &B,
                 const Orientation orientation_B)
{
  Doubles result(n * n, 0);
  // Small matrices stay on one thread
  const size_t columns_per_task = 1 + 40000 / (n * n);
  kernels::parallel_for_chunks(
    n, columns_per_task, [&](const size_t first, const size_t count) {
      for(size_t j = first; j < first + count; ++j)
        for(size_t k = 0; k < n; ++k)
          {
            const double b = orientation_B == Orientation::NORMAL
                               ? B[k + n * j]
                               : B[j + n * k];
            for(size_t i = 0; i < n; ++i)
              result[i + n * j] += A[i + n * k] * b;
          }
    });
  return result;
}
}

std::optional<Matrix>
centrality_correction(const Cholesky_Factor &X_cholesky,
                      const Cholesky_Factor &Y_cholesky, const Matrix &dX,
                      const Matrix &dY, const BigFloat &target_mu,
                      const BigFloat &trial_primal_step_length,
                      const BigFloat &trial_dual_step_length)
{
  constexpr double smallest = 0.1, largest = 10, largest_decrease = 10;
  const size_t n = dX.Height();
  // A 1 x 1 matrix of polynomials of degree 0 has an empty block
  if(n == 0)
    return std::nullopt;
  const int num_words = dX.num_words();

  // With Y = K K^T and G = L^T K / sqrt(target_mu),
  // L^-1 (X + p dX) (Y + d dY) L / target_mu = scaled_X G scaled_Y G^T,
  //   scaled_X = 1 + p L^-1 dX L^-T, scaled_Y = 1 + d K^-1 dY K^-T
  Matrix G_exact(n, n);
  Gemm(Orientation::TRANSPOSE, Orientation::NORMAL, 1 / Sqrt(target_mu),
       X_cholesky.get_L(), Y_cholesky.get_L(), BigFloat(0), G_exact);
  Doubles G, scaled_X, scaled_Y;
  with_words(num_words, [&](auto words) {
    constexpr int W = decltype(words)::value;
    // Only the product with the length is sure to fit into a double
    const auto one_plus = [&](const BigFloat &length, const Matrix &inverse,
                              const Matrix &step) {
      auto scaled = kernels::congruence<W>(Matrix_Access::read<W>(inverse),
                                           Matrix_Access::read<W>(step))
                      .matrix;
      const auto factor = kernels::from_BigFloat<W>(length);
      for(size_t j = 0; j < n; ++j)
        for(size_t i = 0; i < n; ++i)
          scaled(i, j) = scaled(i, j) * factor;
      Doubles result = to_doubles<W>(scaled.view());
      for(size_t i = 0; i < n; ++i)
        result[i + n * i] += 1;
      return result;
    };
    G = to_doubles<W>(Matrix_Access::read<W>(G_exact));
    scaled_X
      = one_plus(trial_primal_step_length, X_cholesky.get_L_inverse(), dX);
    scaled_Y
      = one_plus(trial_dual_step_length, Y_cholesky.get_L_inverse(), dY);
  });
  const Doubles product = multiply(
    n, multiply(n, scaled_X, G, Orientation::NORMAL),
    multiply(n, G, scaled_Y, Orientation::NORMAL), Orientation::TRANSPOSE);
  Doubles symmetric_part(n * n);
  for(size_t j = 0; j < n; ++j)
    for(size_t i = 0; i < n; ++i)
      symmetric_part[i + n * j]
        = (product[i + n * j] + product[j + n * i]) / 2;

  // Skip large norms where roundoff can look like outlying eigenvalues.
  // This heuristic does not bound the eigenvalue errors: many small
  // off-diagonal entries can shift an eigenvalue together.
  constexpr double max_norm = 1e8;
  const double norm = std::sqrt(
    kernels::dot(n * n, symmetric_part.data(), symmetric_part.data()));
  // Not >, which is false for a NaN
  if(!(norm <= max_norm))
    return std::nullopt;

  const auto [eigenvalues, V]
    = kernels::symmetric_eigenvectors(n, std::move(symmetric_part));
  bool is_changed = false;
  Doubles V_changes(V);
  for(size_t k = 0; k < n; ++k)
    {
      const double change = std::max(
        std::clamp(eigenvalues[k], smallest, largest) - eigenvalues[k],
        -largest_decrease);
      is_changed |= change != 0;
      for(size_t i = 0; i < n; ++i)
        V_changes[i + n * k] *= change;
    }
  if(!is_changed)
    return std::nullopt;
  const Doubles changes = multiply(n, V_changes, V, Orientation::TRANSPOSE);

  // T must be symmetric to the last digit. L^-T T L^-1 multiplies what isn't
  // by the condition number of L, and then half of it is copied to the other.
  Matrix T(n, n);
  with_words(num_words, [&](auto words) {
    constexpr int W = decltype(words)::value;
    const auto t = Matrix_Access::write<W>(T);
    for(size_t j = 0; j < n; ++j)
      for(size_t i = 0; i < n; ++i)
        t(i, j) = kernels::from_double<W>(
          changes[std::min(i, j) + n * std::max(i, j)]);
  });
  Matrix T_L_inverse(n, n), result(n, n);
  Gemm(Orientation::NORMAL, Orientation::NORMAL, BigFloat(1), T,
       X_cholesky.get_L_inverse(), BigFloat(0), T_L_inverse);
  Trrk(UpperOrLower::UPPER, Orientation::TRANSPOSE, Orientation::NORMAL,
       target_mu, X_cholesky.get_L_inverse(), T_L_inverse, BigFloat(0),
       result);
  MakeSymmetric(UpperOrLower::UPPER, result);
  return result;
}
}
