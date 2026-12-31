// The Cholesky factor T of a symmetric matrix, A = T T^T, together with T^-1.
//
// Both come out of one recursion of matrix products: where substitution would
// solve with a diagonal block, its inverse is already there. Rounding differs
// from substitution in one way: a product with an inverse that has relative
// errors 2^(-64 K) leaves residuals of up to cond(T) 2^(-64 K) instead of
// 2^(-64 K). So a result that must be as good as substitution in L words is
// computed in K words with 64 (K - L) >= log2 cond(T). That is enough for
// almost all matrices, not for all, so the residual itself is measured.
//
// The rows of A may have very different sizes. That is no loss of accuracy in
// substitution, and it must be none here: A = D A' D, with D the powers of two
// that bring the diagonal of A' to order one, and cond(T') counts, T = D T'.
#pragma once

#include "sdpb/matrix/Factor_Accuracy.hxx"
#include "sdpb/matrix/kernels/dense.hxx"
#include "sdpb/matrix/kernels/triangular_solve.hxx"

#include <algorithm>
#include <cstdint>
#include <optional>
#include <utility>
#include <variant>
#include <vector>

namespace Sdpb::kernels
{
// The lower triangle of A becomes T; inverse := T^-1, with zeros above the
// diagonal. A narrower inverse holds the inverses of just the diagonal
// blocks that fit, each starting at column zero in its rows.
// The rest of A is not touched. False if a pivot is not positive.
template <int L>
[[nodiscard]] bool
factor_and_invert(const Array_View<Fixed_Float<L>> &A,
                  const Array_View<Fixed_Float<L>> &inverse, int num_digits);

// CMakeLists.txt compiles factor_and_invert.cxx from this number of words on
constexpr int min_factor_words = 3;

// A' = D^-1 A D^-1, T' and T'^-1 in K words
template <int K> struct Scaled_Factor
{
  std::vector<int32_t> row_exponents; // log2 of D
  Array<Fixed_Float<K>> factor, inverse;
  // For a reduced factorization, keep A' above the diagonal of factor
  // and its diagonal here, for the check before accepting the factor.
  std::vector<Fixed_Float<K>> input_diagonal;

  // T and T^-1, with zeros above the diagonal
  template <int L> void get_factor(const Array_View<Fixed_Float<L>> &T) const
  {
    for(size_t j = 0; j < T.width; ++j)
      for(size_t i = 0; i < T.height; ++i)
        T(i, j)
          = i < j ? Fixed_Float<L>()
                  : ldexp(kernels::convert<L>(factor(i, j)), row_exponents[i]);
  }
  template <int L>
  void get_inverse(const Array_View<Fixed_Float<L>> &T_inverse) const
  {
    SDPB_ASSERT_EQUAL(inverse.width(), T_inverse.width);
    for(size_t j = 0; j < T_inverse.width; ++j)
      for(size_t i = 0; i < T_inverse.height; ++i)
        T_inverse(i, j)
          = ldexp(kernels::convert<L>(inverse(i, j)), -row_exponents[j]);
  }
};

// Nothing if a pivot is not positive
template <int K, int L>
[[nodiscard]] std::optional<Scaled_Factor<K>>
scale_factor_and_invert(const Array_View<const Fixed_Float<L>> &A,
                        int num_digits = digits_with_guard_word<K>,
                        bool by_blocks = false)
{
  const size_t n = A.height;
  constexpr size_t block_size = 288; // twice a solve panel width
  Scaled_Factor<K> result{
    std::vector<int32_t>(n),
    Array<Fixed_Float<K>>(n, n),
    Array<Fixed_Float<K>>(n, by_blocks ? std::min(n, block_size) : n),
    {}};
  auto &row_exponents = result.row_exponents;
  for(size_t i = 0; i < n; ++i)
    {
      if(A(i, i).is_zero() || A(i, i).sign)
        return std::nullopt;
      row_exponents[i] = half_rounded_up(A(i, i).exponent);
    }
  for(size_t j = 0; j < n; ++j)
    for(size_t i = j; i < n; ++i)
      result.factor(i, j) = kernels::convert<K>(
        ldexp(A(i, j), -row_exponents[i] - row_exponents[j]));
  if(by_blocks)
    {
      result.input_diagonal.resize(n);
      for(size_t j = 0; j < n; ++j)
        {
          result.input_diagonal[j] = result.factor(j, j);
          for(size_t i = 0; i < j; ++i)
            result.factor(i, j) = result.factor(j, i);
        }
    }
  if(!factor_and_invert<K>(result.factor.view(), result.inverse.view(),
                           num_digits))
    return std::nullopt;
  return result;
}

// The largest exponent of the scaled inverse, and the result of checking
// either the full inverse or the reduced factor on a vector.
struct Inverse_Check
{
  int64_t log2_inverse_size, residual_exponent;
};
struct Factor_Check
{
  int64_t log2_inverse_size;
  bool passed;
};

// With all digits, aim for the accuracy of substitution in solver_words.
// If the size estimate alone calls for more storage, try that width first.
// Otherwise the measured residual can require several extra words.
template <int K>
[[nodiscard]] Inverse_Precision
needed_precision(const Inverse_Check &check, const int solver_words,
                 const size_t order)
{
  const int64_t bits
    = 64 * solver_words + check.log2_inverse_size + 2 * ceil_log2(order);
  const int64_t needed = std::max<int64_t>((bits + 63) / 64, solver_words + 1);
  const int64_t extra
    = (check.residual_exponent + 64 * solver_words + 63) / 64;
  return {int(needed > K ? needed : std::max(needed, K + extra)),
          std::nullopt};
}

// With s = log2 |T'^-1|, an entrywise error in A' can cost 2s
// bits in a quadratic form of its inverse. Forming T_21 by
// A_21 T_11^-T can lose another s, in the stored inverse as well
// as in the product. Allow n^2 for the recursive products.
// The digits that a residue product leaves out can cost 4s - 48 bits
// instead of 3s, if both factors of T^-1's corner are large. That is
// more than the estimate for large s, so check the factor itself.
template <int K>
[[nodiscard]] Inverse_Precision
needed_precision(const Factor_Check &check, const Factor_Accuracy &accuracy,
                 const size_t order)
{
  const int64_t growth = std::max<int64_t>(0, check.log2_inverse_size);
  const int64_t bits = accuracy.S_bits + 3 * growth + 2 * ceil_log2(order);
  const int64_t needed = std::max<int64_t>((bits + 63) / 64, min_factor_words);
  // Widen the products too if the check alone requires more storage.
  if(needed <= K && !check.passed)
    return {K + 1, digits_with_guard_word<K + 1>};
  return {int(needed), int((bits + digit_bits - 1) / digit_bits)};
}

struct Checked_Precision
{
  Inverse_Precision precision;
  int64_t log2_inverse_size;
};

template <int K>
[[nodiscard]] Checked_Precision
check_precision(const Scaled_Factor<K> &scaled, int solver_words,
                const std::optional<Factor_Accuracy> &accuracy);

// T'^-1, for products with this accuracy
template <int K>
[[nodiscard]] Triangular_Solve
get_inverse_residues(const Scaled_Factor<K> &scaled, int64_t log2_inverse_size,
                     const std::optional<Factor_Accuracy> &accuracy);

// To multiply by T^-1, where T = D T'
struct Accurate_Inverse
{
  Triangular_Solve products;          // of T'^-1
  std::vector<int32_t> row_exponents; // log2 of D
  Inverse_Precision precision;        // for the next step
};

// A matrix that has a Cholesky factor in L words has cond(T)^2 < 2^(64 L)
template <int L> constexpr int max_factor_words = L + L / 2 + 1;

// The number of words to try next, with all digits in the products. It is the
// same number again if the products had fewer digits.
struct Retry_With
{
  int words;
};

template <int K, int L>
[[nodiscard]] std::variant<Accurate_Inverse, Retry_With>
factor_and_invert_in_words(const Inverse_Precision &precision,
                           const Array_View<const Fixed_Float<L>> &A,
                           const Array_View<Fixed_Float<L>> &factor,
                           const std::optional<Factor_Accuracy> &accuracy)
{
  if constexpr(K < max_factor_words<L>)
    if(K < precision.words)
      return factor_and_invert_in_words<K + 1>(precision, A, factor, accuracy);

  constexpr int full_digits = digits_with_guard_word<K>;
  const int digits = precision.product_digits.value_or(full_digits);
  SDPB_ASSERT(digits > 0 && digits <= full_digits, SDPB_DEBUG_STRING(digits));
  auto scaled = scale_factor_and_invert<K>(A, digits, accuracy.has_value());
  if(!scaled)
    return Retry_With{digits < full_digits ? K : K + 1};
  const auto [needed, log2_inverse_size]
    = check_precision(*scaled, L, accuracy);
  if(needed.words > K || needed.product_digits.value_or(0) > digits)
    return Retry_With{digits < full_digits ? K : needed.words};
  scaled->get_factor(factor);
  return Accurate_Inverse{
    get_inverse_residues(*scaled, log2_inverse_size, accuracy),
    std::move(scaled->row_exponents), needed};
}

// The factor T of a matrix A of L words, and products T^-1 B as accurate as
// substitution in L words, see needed_precision().
//
// One difference from substitution remains. A column of D^-1 B has one
// exponent, so the error of T P - B in row i is relative to D_i times the
// column's largest entry, not to the entry i of B itself.
//
// With a Factor_Accuracy, T and T^-1 B are only as accurate as it says. Then
// the number of words can be smaller than L.
//
// factor := T with zeros above the diagonal; it may be A. Nothing if there is
// no such inverse in max_factor_words: factor is then as before, and
// substitution has to decide. Each retry uses more digits or words.
template <int L>
[[nodiscard]] std::optional<Accurate_Inverse>
factor_and_invert_accurately(const Array_View<const Fixed_Float<L>> &A,
                             const Array_View<Fixed_Float<L>> &factor,
                             const std::optional<Inverse_Precision> &previous,
                             const std::optional<Factor_Accuracy> &accuracy,
                             int &retries)
{
  constexpr int min_words = min_factor_words, max_words = max_factor_words<L>;
  Inverse_Precision precision{min_words, std::nullopt};
  if(previous && previous->product_digits.has_value() == accuracy.has_value())
    precision = *previous;
  precision.words
    = std::clamp(precision.words, accuracy ? min_words : L + 1, max_words);
  for(retries = 0;; ++retries)
    {
      auto result = factor_and_invert_in_words<min_words>(precision, A, factor,
                                                          accuracy);
      if(auto *inverse = std::get_if<Accurate_Inverse>(&result))
        return std::move(*inverse);
      const int words = std::get<Retry_With>(result).words;
      if(precision.words == max_words && words > max_words)
        return std::nullopt;
      precision = {std::min(words, max_words), std::nullopt};
    }
}
}
