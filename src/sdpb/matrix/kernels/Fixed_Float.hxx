// The numbers of the matrix kernels, with a fixed number of words, and dot
// products.
//
// Words used in this folder:
//   word     64 bits of a mantissa. L is always a number of words.
//   digit    24 bits: a digit in base 2^24 of an integer that a product is
//            computed with (Residue_Basis.hxx)
//   residue  such an integer modulo a prime of about 24 bits. A product of
//            matrices is computed modulo many primes, each in floating point.
//   tile     a rectangle of a matrix that is one task for a thread
//   strip    a few rows or columns of a tile, copied for the innermost loop
//            (gemm.hxx)
//
// Fixed_Float<L>: sign, exponent and an L-word normalized mantissa, stored in
// place (no heap, no mpf temporaries).
// value = (-1)^sign * (mantissa / 2^(64 L)) * 2^exponent, with the top bit of
// the mantissa set; zero has exponent == zero_exponent and mantissa == 0.
//
// Accumulator<L>: a two's-complement fixed-point number of L+2 words with a
// given exponent (L+1 words below 2^exponent plus one word for overflow). Sums
// of products are formed in it without normalizing or rounding the terms one
// by one: each full 2L-word product is shifted to the exponent and added with
// carries. With the exponent of the largest term the result is at least as
// accurate as the usual floating-point sum at 64 L bits (64 guard bits), and
// since integer addition is associative, the order of the terms does not
// matter.
#pragma once

#include <gmp.h>
#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace Sdpb
{
namespace kernels
{
// A word. GMP's own type, since from_mpf() and set_mpf() use pointers to its
// words: on macOS uint64_t is another type of the same size.
typedef mp_limb_t u64;
static_assert(sizeof(u64) == 8 && GMP_NAIL_BITS == 0);
typedef unsigned __int128 u128;
static const int zero_exponent = -(1 << 29);

inline int32_t half_rounded_up(const int32_t exponent)
{
  return exponent / 2 + (exponent % 2 > 0);
}

// Guard bits for a sum of n terms: log2(n), rounded up, but at least 1.
inline int ceil_log2(const size_t n)
{
  int result = 1;
  while((size_t(1) << result) < n)
    ++result;
  return result;
}

// Keep zero strictly below every nonzero exponent. Leave room in
// int32_t for sums and differences when computing column scales.
inline int32_t checked_exponent(int64_t exponent)
{
  // Without SDPB_ASSERT, whose code is long: this function is inlined
  if(exponent <= zero_exponent || exponent >= -zero_exponent)
    throw std::overflow_error("Exponent outside the matrix kernel range");
  return int32_t(exponent);
}

// Store the low word of a + b + carry and return the high bit.
inline unsigned char add_carry(unsigned char carry, u64 a, u64 b, u64 &low)
{
#if defined(__AVX2__) && defined(__FMA__)
  unsigned long long result;
  const auto high = _addcarry_u64(carry, a, b, &result);
  low = result;
  return high;
#else
  const u128 sum = u128(a) + b + carry;
  low = u64(sum);
  return static_cast<unsigned char>(sum >> 64);
#endif
}

template <int L> struct Fixed_Float
{
  u64 mantissa[L];
  int32_t exponent;
  int32_t sign; // 1 for a negative number, otherwise 0
  Fixed_Float()
  {
    for(int i = 0; i < L; ++i)
      mantissa[i] = 0;
    exponent = zero_exponent;
    sign = 0;
  }
  bool is_zero() const { return exponent == zero_exponent; }
};

// p[0..2L-1] = a * b (row-wise schoolbook: each step is a 64x64->128
// multiply plus two additions that cannot overflow 128 bits)
template <int L>
static inline __attribute__((always_inline)) void
mul_full(const u64 *a, const u64 *b, u64 *p)
{
  {
    u64 carry = 0;
#pragma GCC unroll 16
    for(int j = 0; j < L; ++j)
      {
        const u128 t = (u128)a[0] * b[j] + carry;
        p[j] = (u64)t;
        carry = (u64)(t >> 64);
      }
    p[L] = carry;
  }
#pragma GCC unroll 16
  for(int i = 1; i < L; ++i)
    {
      u64 carry = 0;
#pragma GCC unroll 16
      for(int j = 0; j < L; ++j)
        {
          const u128 t = (u128)a[i] * b[j] + p[i + j] + carry;
          p[i + j] = (u64)t;
          carry = (u64)(t >> 64);
        }
      p[i + L] = carry;
    }
}

template <int L> struct Accumulator
{
  static constexpr int num_words = L + 2;
  u64 words[num_words];
  int64_t exponent;
  explicit Accumulator(const int64_t exponent) : exponent(exponent)
  {
    for(int i = 0; i < num_words; ++i)
      words[i] = 0;
  }
  // Adds product / 2^(128 L) * 2^(exponent - shift), or subtracts it.
  // product[0..2L-1] is a mantissa of 2L words, and product[2L..3L] must be
  // zero. shift >= 0.
  inline __attribute__((always_inline)) void
  add_shifted(const u64 *product, int64_t shift, bool negative)
  {
    const int q = int(shift >> 6), r = int(shift & 63);
    const u64 *src = product + (L - 1) + q;
    const u64 mask = -(u64)negative;
    unsigned char c = (unsigned char)negative;
#pragma GCC unroll 16
    for(int j = 0; j <= L; ++j)
      {
        const u64 w = (src[j] >> r) | ((src[j + 1] << 1) << (63 - r));
        c = add_carry(c, words[j], w ^ mask, words[j]);
      }
    add_carry(c, words[L + 1], mask, words[L + 1]);
  }
  // Adds x y, or subtracts it
  inline __attribute__((always_inline)) void
  add_product(const Fixed_Float<L> &x, const Fixed_Float<L> &y,
              bool subtract = false)
  {
    const int64_t shift = exponent - ((int64_t)x.exponent + y.exponent);
    if(shift >= 64 * (L + 1))
      return;
    u64 product[3 * L + 1];
    mul_full<L>(x.mantissa, y.mantissa, product);
#pragma GCC unroll 16
    for(int i = 2 * L; i <= 3 * L; ++i)
      product[i] = 0;
    add_shifted(product, shift, x.sign ^ y.sign ^ subtract);
  }
  inline void add(const Fixed_Float<L> &x, bool subtract = false)
  {
    const int64_t shift = exponent - (int64_t)x.exponent;
    if(shift >= 64 * (L + 1))
      return;
    u64 padded[3 * L + 1];
    for(int i = 0; i < L; ++i)
      {
        padded[i] = 0;
        padded[L + i] = x.mantissa[i];
      }
    for(int i = 2 * L; i <= 3 * L; ++i)
      padded[i] = 0;
    add_shifted(padded, shift, x.sign ^ subtract);
  }
  // The sum, truncated to L words
  inline Fixed_Float<L> get() const
  {
    u64 t[num_words];
    const bool negative = words[num_words - 1] >> 63;
    if(negative)
      {
        unsigned char c = 1;
        for(int i = 0; i < num_words; ++i)
          c = add_carry(c, ~words[i], 0, t[i]);
      }
    else
      for(int i = 0; i < num_words; ++i)
        t[i] = words[i];
    int top = num_words - 1;
    while(top >= 0 && t[top] == 0)
      --top;
    Fixed_Float<L> r;
    if(top < 0)
      return r;
    const int lz = __builtin_clzll(t[top]);
    r.sign = negative;
    r.exponent = checked_exponent(exponent + 64 * (int64_t)top + 64 - lz
                                  - 64 * (L + 1));
    for(int i = 0; i < L; ++i)
      {
        const int k = top - (L - 1) + i;
        const u64 hi = k >= 0 ? t[k] : 0, lo = k >= 1 ? t[k - 1] : 0;
        r.mantissa[i] = lz ? ((hi << lz) | (lo >> (64 - lz))) : hi;
      }
    return r;
  }
};

//------------------------------------------------------------------
// scalar operations

template <int L>
static inline Fixed_Float<L>
mul(const Fixed_Float<L> &a, const Fixed_Float<L> &b)
{
  Fixed_Float<L> r;
  if(a.exponent == zero_exponent || b.exponent == zero_exponent)
    return r;
  u64 p[2 * L];
  mul_full<L>(a.mantissa, b.mantissa, p);
  r.sign = a.sign ^ b.sign;
  if(p[2 * L - 1] >> 63)
    {
      for(int i = 0; i < L; ++i)
        r.mantissa[i] = p[L + i];
      r.exponent = checked_exponent(int64_t(a.exponent) + b.exponent);
    }
  else
    {
      for(int i = 0; i < L; ++i)
        r.mantissa[i] = (p[L + i] << 1) | (p[L + i - 1] >> 63);
      r.exponent = checked_exponent(int64_t(a.exponent) + b.exponent - 1);
    }
  return r;
}
template <int L>
static inline Fixed_Float<L>
add(const Fixed_Float<L> &a, const Fixed_Float<L> &b, bool subtract)
{
  Accumulator<L> sum(std::max(a.exponent, b.exponent));
  sum.add(a);
  sum.add(b, subtract);
  return sum.get();
}
template <int L>
static inline Fixed_Float<L>
operator+(const Fixed_Float<L> &a, const Fixed_Float<L> &b)
{
  return add(a, b, false);
}
template <int L>
static inline Fixed_Float<L>
operator-(const Fixed_Float<L> &a, const Fixed_Float<L> &b)
{
  return add(a, b, true);
}
template <int L>
static inline Fixed_Float<L>
operator*(const Fixed_Float<L> &a, const Fixed_Float<L> &b)
{
  return mul(a, b);
}
template <int L>
static inline Fixed_Float<L> operator-(const Fixed_Float<L> &a)
{
  Fixed_Float<L> r(a);
  if(r.exponent != zero_exponent)
    r.sign ^= 1;
  return r;
}
template <int L> static inline Fixed_Float<L> fabs(const Fixed_Float<L> &a)
{
  Fixed_Float<L> r(a);
  r.sign = 0;
  return r;
}
// |a| < |b|
template <int L>
static inline bool abs_less(const Fixed_Float<L> &a, const Fixed_Float<L> &b)
{
  if(a.exponent != b.exponent)
    return a.exponent < b.exponent;
  for(int i = L - 1; i >= 0; --i)
    if(a.mantissa[i] != b.mantissa[i])
      return a.mantissa[i] < b.mantissa[i];
  return false;
}
template <int L>
static inline bool operator<(const Fixed_Float<L> &a, const Fixed_Float<L> &b)
{
  const bool an = a.sign && a.exponent != zero_exponent,
             bn = b.sign && b.exponent != zero_exponent;
  if(an != bn)
    return an;
  return an ? abs_less(b, a) : abs_less(a, b);
}
template <int L>
static inline bool operator>(const Fixed_Float<L> &a, const Fixed_Float<L> &b)
{
  return b < a;
}
template <int L>
static inline Fixed_Float<L> ldexp(const Fixed_Float<L> &a, int k)
{
  Fixed_Float<L> r(a);
  if(r.exponent != zero_exponent)
    r.exponent = checked_exponent(int64_t(r.exponent) + k);
  return r;
}
template <int L> static inline double to_double(const Fixed_Float<L> &a)
{
  if(a.exponent == zero_exponent)
    return 0;
  double d = std::ldexp((double)a.mantissa[L - 1], -64);
  if(L > 1)
    d += std::ldexp((double)a.mantissa[L - 2], -128);
  d = std::ldexp(d, a.exponent);
  return a.sign ? -d : d;
}
template <int L> static inline Fixed_Float<L> from_double(double v)
{
  Fixed_Float<L> r;
  if(v == 0)
    return r;
  int ex;
  const double mant = std::frexp(std::fabs(v), &ex);
  r.mantissa[L - 1] = (u64)std::ldexp(mant, 64);
  r.exponent = ex;
  r.sign = v < 0;
  return r;
}
// change of width (truncation or zero padding)
template <int L2, int L1>
static inline Fixed_Float<L2> convert(const Fixed_Float<L1> &a)
{
  Fixed_Float<L2> r;
  if(a.exponent == zero_exponent)
    return r;
  r.exponent = a.exponent;
  r.sign = a.sign;
  for(int i = 0; i < L2; ++i)
    {
      const int k = L1 - L2 + i;
      r.mantissa[i] = k >= 0 ? a.mantissa[k] : 0;
    }
  return r;
}

//------------------------------------------------------------------
// GMP bridge (division, square root): rare operations

struct Mpf_Tmp
{
  mpf_t a, b, c;
  Mpf_Tmp()
  {
    mpf_init2(a, 64 * 12);
    mpf_init2(b, 64 * 12);
    mpf_init2(c, 64 * 12);
  }
  Mpf_Tmp(const Mpf_Tmp &) = delete;
  Mpf_Tmp &operator=(const Mpf_Tmp &) = delete;
  ~Mpf_Tmp()
  {
    mpf_clear(a);
    mpf_clear(b);
    mpf_clear(c);
  }
};
static inline Mpf_Tmp &mpf_tmp()
{
  static thread_local Mpf_Tmp t;
  return t;
}
// Use the destination precision. A build with only some widths may
// have more words in a matrix entry than in a scalar. Keep the high
// words before shifting. GMP has one extra word for the shift.
template <int L> static inline void set_mpf(mpf_ptr f, const Fixed_Float<L> &a)
{
  if(a.exponent == zero_exponent)
    {
      mpf_set_ui(f, 0);
      return;
    }
  const int words = std::min(L, int(f->_mp_prec));
  for(int i = 0; i < words; ++i)
    f->_mp_d[i] = a.mantissa[L - words + i];
  f->_mp_size = a.sign ? -words : words;
  f->_mp_exp = 0;
  if(a.exponent >= 0)
    mpf_mul_2exp(f, f, a.exponent);
  else
    mpf_div_2exp(f, f, -(long)a.exponent);
}
// Arithmetic temporaries have two extra words for division and square root.
template <int L> static inline void to_mpf(mpf_ptr f, const Fixed_Float<L> &a)
{
  mpf_set_prec(f, 64 * (L + 2));
  set_mpf(f, a);
}
template <int L> static inline Fixed_Float<L> from_mpf(mpf_srcptr f)
{
  Fixed_Float<L> r;
  const int size = f->_mp_size < 0 ? -f->_mp_size : f->_mp_size;
  if(size == 0)
    return r;
  const u64 *d = f->_mp_d;
  const int top = size - 1;
  const int lz = __builtin_clzll(d[top]);
  r.sign = f->_mp_size < 0;
  // Check the GMP limb exponent before multiplying it by 64.
  if(f->_mp_exp <= zero_exponent / 64 || f->_mp_exp > -zero_exponent / 64)
    throw std::overflow_error("GMP exponent outside the matrix kernel range");
  r.exponent = checked_exponent(64 * (int64_t)f->_mp_exp - lz);
  for(int i = 0; i < L; ++i)
    {
      const int k = top - (L - 1) + i;
      const u64 hi = k >= 0 ? d[k] : 0, lo = k >= 1 ? d[k - 1] : 0;
      r.mantissa[i] = lz ? ((hi << lz) | (lo >> (64 - lz))) : hi;
    }
  return r;
}
template <int L>
static inline Fixed_Float<L>
operator/(const Fixed_Float<L> &a, const Fixed_Float<L> &b)
{
  Mpf_Tmp &t = mpf_tmp();
  to_mpf(t.a, a);
  to_mpf(t.b, b);
  mpf_set_prec(t.c, 64 * (L + 2));
  mpf_div(t.c, t.a, t.b);
  return from_mpf<L>(t.c);
}
template <int L> static inline Fixed_Float<L> sqrt(const Fixed_Float<L> &a)
{
  Mpf_Tmp &t = mpf_tmp();
  to_mpf(t.a, a);
  mpf_set_prec(t.c, 64 * (L + 2));
  mpf_sqrt(t.c, t.a);
  return from_mpf<L>(t.c);
}

//------------------------------------------------------------------
// Dot products of x[i stride_x] and y[i stride_y], i = 0 .. n - 1

// The largest exponent of a term, and of the initial value if there is one;
// INT64_MIN if all are zero. A zero factor has no exponent: zero_exponent
// added to a large exponent could otherwise hide every nonzero product.
template <int L>
inline int64_t dot_exponent(const Fixed_Float<L> *initial,
                            const Fixed_Float<L> *x, ptrdiff_t stride_x,
                            const Fixed_Float<L> *y, ptrdiff_t stride_y, int n)
{
  int64_t result
    = initial && !initial->is_zero() ? initial->exponent : INT64_MIN;
  for(int i = 0; i < n; ++i)
    if(!x[i * stride_x].is_zero() && !y[i * stride_y].is_zero())
      result = std::max(result, int64_t(x[i * stride_x].exponent)
                                  + y[i * stride_y].exponent);
  return result;
}

// The sum of the initial value, if there is one, and the terms that
// add_product(sum, x_i, y_i) adds to an Accumulator
template <int L, class Add_Product>
static inline __attribute__((always_inline)) Fixed_Float<L>
sum_products(const Fixed_Float<L> *initial, const Fixed_Float<L> *x,
             ptrdiff_t stride_x, const Fixed_Float<L> *y, ptrdiff_t stride_y,
             int n, const Add_Product &add_product)
{
  const auto exponent = dot_exponent(initial, x, stride_x, y, stride_y, n);
  if(exponent == INT64_MIN)
    return Fixed_Float<L>();
  Accumulator<L> sum(exponent);
  if(initial && !initial->is_zero())
    sum.add(*initial);
  for(int i = 0; i < n; ++i)
    if(!x[i * stride_x].is_zero() && !y[i * stride_y].is_zero())
      add_product(sum, x[i * stride_x], y[i * stride_y]);
  return sum.get();
}

// These form all words of each product. dot_upper.hxx has faster ones.
template <int L>
static inline Fixed_Float<L>
strided_dot(const Fixed_Float<L> *x, ptrdiff_t stride_x,
            const Fixed_Float<L> *y, ptrdiff_t stride_y, int n)
{
  return sum_products<L>(
    nullptr, x, stride_x, y, stride_y, n,
    [](auto &sum, const auto &x_i, const auto &y_i)
      __attribute__((always_inline)) { sum.add_product(x_i, y_i); });
}
// initial + x.y
template <int L>
static inline Fixed_Float<L>
add_strided_dot(const Fixed_Float<L> &initial, const Fixed_Float<L> *x,
                ptrdiff_t stride_x, const Fixed_Float<L> *y,
                ptrdiff_t stride_y, int n)
{
  return sum_products<L>(
    &initial, x, stride_x, y, stride_y, n,
    [](auto &sum, const auto &x_i, const auto &y_i)
      __attribute__((always_inline)) { sum.add_product(x_i, y_i); });
}
// initial - x.y
template <int L>
static inline Fixed_Float<L>
subtract_strided_dot(const Fixed_Float<L> &initial, const Fixed_Float<L> *x,
                     ptrdiff_t stride_x, const Fixed_Float<L> *y,
                     ptrdiff_t stride_y, int n)
{
  return sum_products<L>(
    &initial, x, stride_x, y, stride_y, n,
    [](auto &sum, const auto &x_i, const auto &y_i)
      __attribute__((always_inline)) { sum.add_product(x_i, y_i, true); });
}
// sum_i x[i] y[index[i]]
template <int L>
static inline Fixed_Float<L>
sparse_dot(const Fixed_Float<L> *x, const int *index, const Fixed_Float<L> *y,
           int n)
{
  int64_t exponent = INT64_MIN;
  for(int i = 0; i < n; ++i)
    if(!x[i].is_zero() && !y[index[i]].is_zero())
      exponent
        = std::max(exponent, int64_t(x[i].exponent) + y[index[i]].exponent);
  if(exponent == INT64_MIN)
    return Fixed_Float<L>();
  Accumulator<L> sum(exponent);
  for(int i = 0; i < n; ++i)
    if(!x[i].is_zero() && !y[index[i]].is_zero())
      sum.add_product(x[i], y[index[i]]);
  return sum.get();
}
}
}
