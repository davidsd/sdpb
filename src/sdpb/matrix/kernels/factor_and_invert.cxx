#include "sdpb/matrix/kernels/factor_and_invert.hxx"

#include <random>

namespace Sdpb::kernels
{
template <int L>
bool factor_and_invert(const Array_View<Fixed_Float<L>> &A,
                       const Array_View<Fixed_Float<L>> &inverse)
{
  const size_t n = A.height;
  if(n <= loop_order)
    {
      if(!cholesky<L>(A))
        return false;
      invert_lower<L>(A, inverse);
      return true;
    }
  const size_t half = n / 2, rest = n - half;
  const auto corner_inverse = inverse.block(0, 0, half, half),
             below_inverse = inverse.block(half, 0, rest, half),
             trailing = A.block(half, half, rest, rest),
             trailing_inverse = inverse.block(half, half, rest, rest);
  constexpr int num_digits = digits_with_guard_word<L>;
  if(!factor_and_invert<L>(A.block(0, 0, half, half), corner_inverse))
    return false;
  // T_21 = A_21 T_11^-T
  const auto below = A.block(half, 0, rest, half);
  residue_product<L>(
    Residue_Matrix(Residues_Of::rows, num_digits,
                   Array_View<const Fixed_Float<L>>(below)),
    Residue_Matrix(Residues_Of::rows, num_digits,
                   Array_View<const Fixed_Float<L>>(corner_inverse)),
    [&](const size_t i, const size_t j, const Fixed_Float<L> &sum) {
      below(i, j) = sum;
    });
  // A_22 := A_22 - T_21 T_21^T, its lower triangle
  const Residue_Matrix below_factor(Residues_Of::rows, num_digits,
                                    Array_View<const Fixed_Float<L>>(below));
  residue_product<L + 1>(
    below_factor, below_factor,
    [&](const size_t i, const size_t j, const Fixed_Float<L + 1> &sum) {
      Fixed_Float<L> &entry = trailing(j, i);
      entry = kernels::convert<L>(kernels::convert<L + 1>(entry) - sum);
    },
    Entries::upper_triangle);
  if(!factor_and_invert<L>(trailing, trailing_inverse))
    return false;
  // (T^-1)_21 = -T_22^-1 T_21 T_11^-1
  Array<Fixed_Float<L>> product(rest, half);
  residue_product<L>(
    below_factor,
    Residue_Matrix(Residues_Of::columns, num_digits,
                   Array_View<const Fixed_Float<L>>(corner_inverse)),
    [&](const size_t i, const size_t j, const Fixed_Float<L> &sum) {
      product(i, j) = sum;
    });
  residue_product<L>(
    Residue_Matrix(Residues_Of::rows, num_digits,
                   Array_View<const Fixed_Float<L>>(trailing_inverse)),
    Residue_Matrix(Residues_Of::columns, num_digits,
                   Array_View<const Fixed_Float<L>>(product.view())),
    [&](const size_t i, const size_t j, const Fixed_Float<L> &sum) {
      below_inverse(i, j) = -sum;
    });
  for(size_t j = half; j < n; ++j)
    for(size_t i = 0; i < half; ++i)
      inverse(i, j) = Fixed_Float<L>();
  return true;
}

template <int K>
int needed_words(const Scaled_Factor<K> &scaled, const int solver_words)
{
  const auto &T = scaled.factor;
  const auto &T_inverse = scaled.inverse;
  const size_t n = T.height();
  // |T'| <= 1, so cond(T') <= n^2 max |T'^-1|, and a product adds up n
  // rounding errors
  const int64_t bits = 64 * solver_words
                       + largest_abs<K>(T_inverse.view()).exponent
                       + 2 * ceil_log2(n);
  const int64_t needed = std::max<int64_t>((bits + 63) / 64, solver_words + 1);
  if(needed > K)
    return int(needed);

  // For a random v nothing large cancels but by a rare chance. In K words the
  // errors of these products are below 2^(-64 solver_words), as needed <= K
  std::vector<Fixed_Float<K>> v(n), solution(n);
  std::mt19937_64 random(1);
  for(auto &entry : v)
    entry = from_double<K>(double(random() >> 11) * 0x1p-52 - 1);
  int64_t residual = zero_exponent;
  for(size_t i = 0; i < n; ++i)
    {
      solution[i] = strided_dot<K>(&T_inverse(i, 0), n, v.data(), 1, i + 1);
      residual = std::max<int64_t>(
        residual,
        subtract_strided_dot<K>(v[i], &T(i, 0), n, solution.data(), 1, i + 1)
          .exponent);
    }
  return int(std::max(needed, K + (residual + 64 * solver_words + 63) / 64));
}

// CMakeLists.txt compiles this file once for each number of words
template bool
factor_and_invert(const Array_View<Fixed_Float<SDPB_WORDS_COMPILED>> &,
                  const Array_View<Fixed_Float<SDPB_WORDS_COMPILED>> &);
template int needed_words(const Scaled_Factor<SDPB_WORDS_COMPILED> &, int);
}
