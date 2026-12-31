// The smallest eigenvalue of L^-1 D L^-T, D symmetric, if it limits the step.
// Kept as accurate as the step length needs it.
// When a double is enough is decided as in SDPviBe, by Antoine Tilloy.
#pragma once

#include "sdpb/matrix/kernels/dense.hxx"

#include "sdpb/matrix/kernels/smallest_eigenvalue.hxx"

#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>

namespace Sdpb::kernels
{
// min(-gamma / eigenvalue, 1) for an eigenvalue at the boundary of the cone:
// the step length that a smallest eigenvalue allows
template <int L>
Fixed_Float<L>
step_length(const Fixed_Float<L> &eigenvalue, const Fixed_Float<L> &gamma)
{
  if(-gamma < eigenvalue)
    return one<L>();
  return -gamma / eigenvalue;
}

// C = L^-1 D L^-T, with a bound 2^log2_error on the error of an entry
template <int L> struct Congruence
{
  Array<Fixed_Float<L>> matrix;
  int64_t log2_error;
};

// The error is below 2^-60 of the largest entry of C, unless
// digits_with_guard_word<L> digits are too few for that.
//
// C has entries of order one, made from large ones that cancel, so the digits
// it needs are those of a double and those that cancel. The bound follows from
// the largest entry in each row of the factors, once powers of two have moved
// from L^-1 to D so that every column of L^-1 is of order one.
//
// It begins with a few digits, enough for a double, and takes more until the
// bound is small enough.
template <int L>
Congruence<L> congruence(const Array_View<const Fixed_Float<L>> &L_inverse,
                         const Array_View<const Fixed_Float<L>> &D)
{
  constexpr int min_digits = 4;
  constexpr int max_digits = digits_with_guard_word<L>;
  constexpr int64_t accuracy = 60;
  const size_t N = D.height;
  const int log2_N = ceil_log2(N);

  std::vector<int32_t> column_exponent(N, zero_exponent);
  for(size_t j = 0; j < N; ++j)
    for(size_t i = j; i < N; ++i)
      column_exponent[j]
        = std::max(column_exponent[j], L_inverse(i, j).exponent);
  Array<Fixed_Float<L>> L_scaled(N, N), D_scaled(N, N), half(N, N),
    result(N, N);
  for(size_t j = 0; j < N; ++j)
    for(size_t i = 0; i < N; ++i)
      {
        L_scaled(i, j) = ldexp(L_inverse(i, j), -column_exponent[j]);
        D_scaled(i, j)
          = ldexp(D(i, j), column_exponent[i] + column_exponent[j]);
      }
  int num_digits = min_digits;
  for(;;)
    {
      // half = L^-1 D, C = half L^-T
      const Residue_Matrix left(
        Residues_Of::rows, num_digits,
        Array_View<const Fixed_Float<L>>(L_scaled.view())),
        D_right(Residues_Of::columns, num_digits,
                Array_View<const Fixed_Float<L>>(D_scaled.view()));
      residue_product<L>(left, D_right,
                         [&](const size_t i, const size_t j,
                             const Fixed_Float<L> &sum) { half(i, j) = sum; });
      const Residue_Matrix half_left(
        Residues_Of::rows, num_digits,
        Array_View<const Fixed_Float<L>>(half.view()));
      residue_product<L>(
        half_left, left,
        [&](const size_t i, const size_t j, const Fixed_Float<L> &sum) {
          result(i, j) = result(j, i) = sum;
        },
        Entries::upper_triangle);

      const auto largest_exponent = [&](const Residue_Matrix &factor) {
        return int64_t(
          *std::max_element(factor.exponents.begin(), factor.exponents.end()));
      };
      const int64_t largest_D = largest_exponent(D_right);
      int64_t exponent = zero_exponent;
      for(size_t i = 0; i < N; ++i)
        exponent = std::max({exponent, left.exponents[i] + largest_D + log2_N,
                             int64_t(half_left.exponents[i])});
      exponent += largest_exponent(left) + log2_N + 2;

      const int64_t bits
        = accuracy + exponent
          - largest_abs<L>(Array_View<const Fixed_Float<L>>(result.view()))
              .exponent;
      const int needed = int(std::clamp<int64_t>(
        (bits + digit_bits - 1) / digit_bits, min_digits, max_digits));
      const bool enough = needed <= num_digits || num_digits == max_digits;
      const int64_t log2_error = exponent - int64_t(digit_bits) * num_digits;
      num_digits = needed;
      if(enough)
        return {std::move(result), log2_error};
    }
}

// The smallest eigenvalue of L^-1 D L^-T, X = L L^T, if it is at or below
// -gamma. None otherwise: the step is full. It is computed in double
// if the error changes the step length by less than 1e-10 of itself, as SDPB
// decides it. Otherwise by bisection: it is above t if D - t X has a Cholesky
// factor. That test has the rounding errors of the full precision, entry by
// entry, whatever the congruence has lost.
//
// A full step can end the solve with a feasible point, so the double never
// decides whether a step is full when -gamma is within its error.
template <int L>
std::optional<Fixed_Float<L>>
step_limiting_eigenvalue(const Array_View<const Fixed_Float<L>> &L_inverse,
                         const Array_View<const Fixed_Float<L>> &X,
                         const Array_View<const Fixed_Float<L>> &D,
                         const Fixed_Float<L> &gamma)
{
  const int n = int(D.height);
  if(n == 0)
    return std::nullopt;
  const Congruence<L> C = congruence<L>(L_inverse, D);
  const auto &A = C.matrix;
  const Fixed_Float<L> largest_entry
    = largest_abs<L>(Array_View<const Fixed_Float<L>>(A.view()));
  const int32_t scale = largest_entry.is_zero() ? 0 : largest_entry.exponent;
  std::vector<double> scaled(size_t(n) * n);
  double sum_of_squares = 0;
  for(int j = 0; j < n; ++j)
    for(int i = 0; i < n; ++i)
      {
        const double value = 0.5
                             * (to_double(ldexp(A(i, j), -scale))
                                + to_double(ldexp(A(j, i), -scale)));
        scaled[i + size_t(j) * n] = value;
        sum_of_squares += value * value;
      }
  const auto number
    = [&](const double x) { return ldexp(kernels::from_double<L>(x), scale); };
  const Fixed_Float<L> eigenvalue
    = number(smallest_eigenvalue(n, scaled.data())),
    error = number((n + 2) * std::ldexp(1.0, -52) * std::sqrt(sum_of_squares))
            + ldexp(kernels::from_double<L>(n),
                    int32_t(std::max(C.log2_error, int64_t(scale) - 64 * L)));
  Fixed_Float<L> low = eigenvalue - error, high = eigenvalue + error;
  if(-gamma < low)
    return std::nullopt;
  const auto resolved = [&](const double tolerance) {
    return !(step_length(low, gamma)
             < step_length(high, gamma)
                 * kernels::from_double<L>(1 - tolerance));
  };
  const bool is_near_cutoff = -gamma < high;
  if(!is_near_cutoff && resolved(1e-10))
    return eigenvalue;

  const auto is_above = [&](const Fixed_Float<L> &t) {
    Array<Fixed_Float<L>> shifted(n, n);
    for(int j = 0; j < n; ++j)
      for(int i = j; i < n; ++i)
        shifted(i, j) = D(i, j) - t * X(i, j);
    return cholesky<L>(shifted.view());
  };
  if(is_near_cutoff)
    {
      // On the cutoff itself the step isn't full. gamma is rounded too, so
      // what is within a word of the last place counts as on it
      if(is_above(ldexp(gamma, -64 * (L - 1)) - gamma))
        return std::nullopt;
      high = -gamma;
    }
  // low < high < 0. By exponents first: the bounds can be far apart. The
  // tolerance is the smallest possible: 1 - 1e-16 is the last double below 1.
  constexpr double bisection_tolerance = 1e-16;
  while(!resolved(bisection_tolerance))
    {
      const Fixed_Float<L> middle
        = low.exponent > high.exponent + 1
            ? -ldexp(one<L>(), (low.exponent + high.exponent) / 2 - 1)
            : ldexp(low + high, -1);
      (is_above(middle) ? low : high) = middle;
    }
  return low;
}
}
