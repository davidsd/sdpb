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

#include "sdpb/matrix/kernels/dense.hxx"
#include "sdpb/matrix/kernels/residue_product.hxx"

#include <algorithm>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

namespace Sdpb::kernels
{
// The lower triangle of A becomes T; inverse := T^-1, with zeros above the
// diagonal. The rest of A is not touched. False if a pivot is not positive.
template <int L>
[[nodiscard]] bool
factor_and_invert(const Array_View<Fixed_Float<L>> &A,
                  const Array_View<Fixed_Float<L>> &inverse);

// A' = D^-1 A D^-1, T' and T'^-1 in K words
template <int K> struct Scaled_Factor
{
  std::vector<int32_t> row_exponents; // log2 of D
  Array<Fixed_Float<K>> factor, inverse;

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
scale_factor_and_invert(const Array_View<const Fixed_Float<L>> &A)
{
  const size_t n = A.height;
  Scaled_Factor<K> result{std::vector<int32_t>(n), Array<Fixed_Float<K>>(n, n),
                          Array<Fixed_Float<K>>(n, n)};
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
  if(!factor_and_invert<K>(result.factor.view(), result.inverse.view()))
    return std::nullopt;
  return result;
}

// The number of words in which T'^-1 is as accurate as substitution in
// solver_words. It follows from the condition number, which T'^-1 shows, and
// from what T' T'^-1 v - v leaves of a vector v.
template <int K>
[[nodiscard]] int
needed_words(const Scaled_Factor<K> &scaled, int solver_words);

// To multiply by T^-1, where T = D T'
struct Accurate_Inverse
{
  Residue_Matrix residues;            // of T'^-1
  std::vector<int32_t> row_exponents; // log2 of D
  int words;                          // that it needed
};

// A matrix that has a Cholesky factor in L words has cond(T)^2 < 2^(64 L)
template <int L> constexpr int max_factor_words = L + L / 2 + 1;

// The inverse if K = words are enough, else nothing, and words is the number
// to try next
template <int K, int L>
[[nodiscard]] std::optional<Accurate_Inverse>
factor_and_invert_in_words(int &words,
                           const Array_View<const Fixed_Float<L>> &A,
                           const Array_View<Fixed_Float<L>> &factor)
{
  if constexpr(K < max_factor_words<L>)
    if(K < words)
      return factor_and_invert_in_words<K + 1>(words, A, factor);

  auto scaled = scale_factor_and_invert<K>(A);
  // Without a factor, perhaps only for want of words
  words = scaled ? needed_words(*scaled, L) : K + 1;
  if(words > K)
    return std::nullopt;
  scaled->get_factor(factor);
  return Accurate_Inverse{
    Residue_Matrix(Residues_Of::rows, digits_with_guard_word<K - 1>,
                   Array_View<const Fixed_Float<K>>(scaled->inverse.view())),
    std::move(scaled->row_exponents), words};
}

// The factor T of a matrix A of L words, and products T^-1 B as accurate as
// substitution in L words, see needed_words().
//
// One difference from substitution remains. A column of D^-1 B has one
// exponent, so the error of T P - B in row i is relative to D_i times the
// column's largest entry, not to the entry i of B itself.
//
// factor := T with zeros above the diagonal; it may be A. Nothing if there is
// no such inverse in max_factor_words: factor is then as before, and
// substitution has to decide. first_words: the number of words to try first.
template <int L>
[[nodiscard]] std::optional<Accurate_Inverse>
factor_and_invert_accurately(const Array_View<const Fixed_Float<L>> &A,
                             const Array_View<Fixed_Float<L>> &factor,
                             const std::optional<int> first_words)
{
  constexpr int min_words = L + 1, max_words = max_factor_words<L>;
  int words
    = std::clamp(first_words.value_or(min_words), min_words, max_words);
  for(;;)
    {
      const int tried = words;
      auto inverse = factor_and_invert_in_words<min_words>(words, A, factor);
      if(inverse)
        return inverse;
      if(tried == max_words)
        return std::nullopt;
      words = std::min(words, max_words);
    }
}
}
