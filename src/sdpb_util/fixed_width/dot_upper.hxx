// a faster dot kernel for fp.hxx's F<L>. fastsolve::dotk forms each full 2L-limb product
// row by row (each 64x64 multiply waits for the previous carry) and then adds
// the product's top L + 1 limbs, shifted to the anchor, to the accumulator.
// dotu does the same with
//  - the product formed column by column (product scanning: independent
//    multiplies into a 192-bit column sum), and
//  - only the columns that the accumulator reads (limbs L - 1 and up) plus one
//    more, column L - 2, for its carries: 26 of 36 multiplies at L = 6, 119 of
//    196 at L = 14.
// The carries of columns 0 .. L - 3 are dropped: less than (L - 2) 2^(64 (L - 1))
// per product of normalized mantissas (>= 2^(128 L - 2)), i.e. below
// 2^(-64 L - 58) relative to each term, under the accumulator's guard limb
// (fp.hxx: the terms themselves are truncated at 2^(-64 (L + 1)) relative to
// the anchor). The result is truncated to L limbs once, as dotk's.
#pragma once

#include "fp.hxx"

namespace fastsolve
{
  // p[L - 1 .. 2 L - 1] = the limbs of a * b, up to the carries of columns
  // 0 .. L - 3 (p[L - 2] is written, lower limbs are not). Column K sums
  // a[I] b[K - I] in a 192-bit (u128 + u64) accumulator; the recursion over
  // templates unrolls it completely (GCC's unroll pragmas did not, with
  // bounds that depend on the outer index: 2.3x slower).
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

  template <int L>
  static inline __attribute__((always_inline)) void
  addmul_upper(Acc<L> &acc, const F<L> &x, const F<L> &y, const int neg)
  {
    const int64_t d = acc.E - ((int64_t)x.e + y.e);
    if(d >= 64 * (L + 1))
      return;
    u64 buf[3 * L + 1];
    mul_upper<L>(x.m, y.m, buf);
#pragma GCC unroll 16
    for(int i = 2 * L; i <= 3 * L; ++i)
      buf[i] = 0;
    acc.add_buf(buf, d, x.s ^ y.s ^ neg);
  }

  // dotk with addmul_upper: (init ? *init : 0) + (neg ? -1 : 1) sum_i x[i ix] y[i iy]
  template <int L>
  static inline F<L>
  dotu(const F<L> *x, ptrdiff_t ix, const F<L> *y, ptrdiff_t iy, int n,
       const F<L> *init = nullptr, int neg = 0)
  {
    int64_t E = init ? (int64_t)init->e : (int64_t)2 * EZERO;
    {
      const F<L> *px = x, *py = y;
      for(int i = 0; i < n; ++i)
        {
          const int64_t ex = (int64_t)px->e + py->e;
          if(ex > E)
            E = ex;
          px += ix;
          py += iy;
        }
    }
    if(E < EZERO / 2)
      return F<L>();
    Acc<L> acc;
    acc.init(E);
    if(init)
      acc.add(*init);
    for(int i = 0; i < n; ++i)
      {
        addmul_upper<L>(acc, *x, *y, neg);
        x += ix;
        y += iy;
      }
    return acc.get();
  }
}
