// Faster dot products of Fixed_Float<L>. strided_dot() in Fixed_Float.hxx forms each
// full 2L-word product row by row (each 64x64 multiply waits for the previous
// carry) and then adds the product's top L + 1 words, shifted, to the
// Accumulator. The functions here do the same with
//  - the product formed column by column (product scanning: independent
//    multiplies into a 192-bit column sum), and
//  - only the columns that the accumulator reads (words L - 1 and up) plus one
//    more, column L - 2, for its carries: 26 of 36 multiplies at L = 6, 119 of
//    196 at L = 14.
// The carries of columns 0 .. L - 3 are dropped: less than
// (L - 2) 2^(64 (L - 1)) per product of normalized mantissas
// (>= 2^(128 L - 2)), i.e. below 2^(-64 L - 58) relative to each term, under
// the accumulator's guard word (Fixed_Float.hxx: the terms themselves are truncated at
// 2^(-64 (L + 1)) relative to the largest one). So the last bits can differ
// from those of strided_dot().
#pragma once

#include "sdpb/matrix/kernels/Fixed_Float.hxx"

namespace Sdpb
{
namespace kernels
{
// p[L - 1 .. 2 L - 1] = the words of a * b, up to the carries of columns
// 0 .. L - 3 (p[L - 2] is written, lower words are not). Column K sums
// a[I] b[K - I] in a 192-bit (u128 + u64) accumulator. The recursion over
// templates unrolls it completely, which GCC's unroll pragmas do not if the
// bounds depend on the outer index.
namespace upper_detail
{
template <int L, int K, int I, int I1>
static inline __attribute__((always_inline)) void
terms(const u64 *a, const u64 *b, u128 &acc, u64 &hi)
{
  if constexpr(I <= I1)
    {
      const u128 t = (u128)a[I] * b[K - I];
      acc += t;
      hi += (acc < t);
      terms<L, K, I + 1, I1>(a, b, acc, hi);
    }
}
template <int L, int K>
static inline __attribute__((always_inline)) void
columns(const u64 *a, const u64 *b, u64 *p, u128 &acc, u64 &hi)
{
  if constexpr(K == 2 * L - 1)
    p[K] = (u64)acc;
  else
    {
      constexpr int i0 = K - (L - 1) > 0 ? K - (L - 1) : 0,
                    i1 = K < L - 1 ? K : L - 1;
      terms<L, K, i0, i1>(a, b, acc, hi);
      p[K] = (u64)acc;
      acc = (acc >> 64) | ((u128)hi << 64);
      hi = 0;
      columns<L, K + 1>(a, b, p, acc, hi);
    }
}
}
template <int L>
static inline __attribute__((always_inline)) void
mul_upper(const u64 *a, const u64 *b, u64 *p)
{
  u128 acc = 0;
  u64 hi = 0;
  upper_detail::columns<L, (L >= 2 ? L - 2 : 0)>(a, b, p, acc, hi);
}

// sum.add_product(x, y, subtract) by mul_upper()
template <int L>
static inline __attribute__((always_inline)) void
add_product_upper(Accumulator<L> &sum, const Fixed_Float<L> &x,
                  const Fixed_Float<L> &y, const bool subtract)
{
  const int64_t shift = sum.exponent - ((int64_t)x.exponent + y.exponent);
  if(shift >= 64 * (L + 1))
    return;
  u64 product[3 * L + 1];
  mul_upper<L>(x.mantissa, y.mantissa, product);
#pragma GCC unroll 16
  for(int i = 2 * L; i <= 3 * L; ++i)
    product[i] = 0;
  sum.add_shifted(product, shift, x.sign ^ y.sign ^ subtract);
}

// initial - x.y (Fixed_Float.hxx)
template <int L>
static inline Fixed_Float<L>
subtract_strided_dot_upper(const Fixed_Float<L> &initial,
                           const Fixed_Float<L> *x, ptrdiff_t stride_x,
                           const Fixed_Float<L> *y, ptrdiff_t stride_y, int n)
{
  return sum_products<L>(
    &initial, x, stride_x, y, stride_y, n,
    [](auto &sum, const auto &x_i, const auto &y_i) __attribute__((
      always_inline)) { add_product_upper<L>(sum, x_i, y_i, true); });
}
}
}
