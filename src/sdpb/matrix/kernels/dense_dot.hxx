// Dense C - A B with one fixed-width accumulation per output. Packing
// amortizes exponent alignment across all the dots sharing a row or column.
// Independent dots run in four lanes. Dependent dots still use
// subtract_strided_dot_upper().
#pragma once

#include "sdpb/matrix/kernels/dot_upper.hxx"
#include <algorithm>
#include <cfenv>
#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

namespace Sdpb
{
namespace kernels
{
#if defined(__AVX2__) && defined(__FMA__) && defined(__GNUC__)                \
  && !defined(__clang__)
namespace dense_detail
{
// A row with maximum exponent e is represented in units of 2^e. Truncate
// each signed mantissa towards zero after count base-2^bits digits.
template <int L> struct Wide_Digits
{
  // With 17 words, 49 bits need no more digits than 50 do, and longer sums fit
  // in 64 bits
  static constexpr int bits = L == 17 ? 49 : 50;
  // One digit is for the gap between separate maxima and the largest paired
  // exponent
  static constexpr int count = (64 * L + 70 + bits - 1) / bits + 1;
  static constexpr int max_gap = count * bits - 64 * L - 70;
  static constexpr u64 mask = (1ull << bits) - 1;
  double v[count];

  void pack(const Fixed_Float<L> &x, int e)
  {
    for(int i = 0; i < count; ++i)
      {
        int64_t bit = 64 * L + int64_t(e) - x.exponent - (i + 1) * bits;
        u64 w = 0;
        if(bit >= 0 && bit < 64 * L)
          {
            w = x.mantissa[bit / 64] >> (bit % 64);
            if(bit % 64 && bit / 64 + 1 < L)
              w |= x.mantissa[bit / 64 + 1] << (64 - bit % 64);
          }
        else if(bit < 0 && bit > -64)
          w = x.mantissa[0] << (-bit);
        v[i] = x.sign ? -double(w & mask) : double(w & mask);
      }
  }
  // above: what earlier sums carried out of digit zero
  static Fixed_Float<L>
  unpack(const int64_t sums[][4], int lane, int64_t above,
         int64_t sum_exponent, int gap, const Fixed_Float<L> &initial)
  {
    Accumulator<L> acc(sum_exponent);
    // Normalize at the largest *product* exponent. Using the larger sum
    // of separate maxima here would discard gap bits of the guard word.
    static_assert(max_gap < 2 * bits);
    int64_t carry = 0;
    for(int i = count - 1; i >= 0; --i)
      {
        int64_t t = sums[i][lane] + carry;
        carry = t >> bits;
        u64 digit = u64(t) & mask;
        int shift = 64 * (L + 1) + gap - (i + 1) * bits;
        if(shift >= 0)
          {
            acc.words[shift / 64] |= digit << (shift % 64);
            if(shift % 64 && shift / 64 < L + 1)
              acc.words[shift / 64 + 1] |= digit >> (64 - shift % 64);
          }
        else if(shift > -bits)
          acc.words[0] |= digit >> (-shift);
      }
    carry += above;
    // Insert the signed carry at the same scale as digit zero. If
    // the initial value dominates, sign-extend it through the top word.
    const int pos = 64 * (L + 1) + gap, q = pos / 64, r = pos % 64;
    if(q < L + 2)
      acc.words[q] |= u64(carry) << r;
    if(q < L + 1)
      {
        acc.words[q + 1] = u64((carry >> 1) >> (63 - r));
        std::fill(acc.words + q + 2, acc.words + L + 2, u64(carry >> 63));
      }
    if(!initial.is_zero())
      acc.add(initial, true);
    return -acc.get();
  }
};

// One digit of each of four dot products that are computed side by side, the
// lanes
struct alignas(32) Double_x4
{
  double v[4];
};

// Digits first .. last - 1 of the four sums of n products x y, before carries
// are propagated. Keep them in registers across all n terms.
// The two biased FMAs return integers directly in the significand fields.
template <int first, int last, int L>
static void
band(const Double_x4 *x, const Wide_Digits<L> *y, int n, int64_t sums[][4])
{
  constexpr int bits = Wide_Digits<L>::bits, count = Wide_Digits<L>::count;
  const __m256d bias = _mm256_set1_pd(0x1.8p52 * (1ull << bits));
  const __m256d both = _mm256_add_pd(bias, _mm256_set1_pd(0x1.8p52));
  __m256i s[last - first];
  for(int j = first; j < last; ++j)
    {
      u64 high = 0x4338000000000000ULL + (u64(bits) << 52);
      u64 low = 0x4338000000000000ULL;
      s[j - first] = _mm256_set1_epi64x(-n * ((j + 1) * high + j * low));
    }
  for(int k = 0; k < n; ++k)
    {
#pragma GCC unroll 32
      for(int i = 0; i < last; ++i)
        {
          auto a = _mm256_load_pd(x[k * count + i].v);
#pragma GCC unroll 32
          for(int j = std::max(0, first - 1 - i); j < last - i; ++j)
            {
              auto b = _mm256_set1_pd(y[k].v[j]);
              auto hi = _mm256_fmadd_pd(a, b, bias);
              if(i + j >= first)
                s[i + j - first] = _mm256_add_epi64(s[i + j - first],
                                                    _mm256_castpd_si256(hi));
              if(i + j + 1 < last)
                {
                  auto lo = _mm256_fmadd_pd(a, b, _mm256_sub_pd(both, hi));
                  s[i + j + 1 - first] = _mm256_add_epi64(
                    s[i + j + 1 - first], _mm256_castpd_si256(lo));
                }
            }
        }
    }
  for(int j = first; j < last; ++j)
    _mm256_storeu_si256((__m256i *)sums[j], s[j - first]);
}

// All digits from first on, eight at a time
template <int first, int L>
static void
bands(const Double_x4 *x, const Wide_Digits<L> *y, int n, int64_t sums[][4])
{
  constexpr int count = Wide_Digits<L>::count,
                last = first + 8 < count ? first + 8 : count;
  band<first, last, L>(x, y, n, sums);
  if constexpr(last < count)
    bands<last>(x, y, n, sums);
}

// c - a b in one lane, from the sums of its digits. Digit zero is in units of
// 2^exponent. If every single product is far below that unit, too few digits
// are left and the sum is formed anew.
template <int L>
Fixed_Float<L> finish(const Fixed_Float<L> *a, const Fixed_Float<L> *b, int n,
                      const Fixed_Float<L> &c, const int64_t sums[][4],
                      int lane, int64_t exponent, int64_t above = 0)
{
  const auto sum_exponent = dot_exponent(&c, a, 1, b, 1, n);
  if(sum_exponent == INT64_MIN)
    return Fixed_Float<L>();
  const int64_t gap = exponent - sum_exponent;
  if(gap > Wide_Digits<L>::max_gap)
    return subtract_strided_dot_upper<L>(c, a, 1, b, 1, n);
  if(gap <= -64 * (L + 1))
    return c; // every term is below the guard word
  return Wide_Digits<L>::unpack(sums, lane, above, sum_exponent, int(gap), c);
}

// The digits of value in units of 2^exponent, to one lane of x
template <int L>
void pack_lane(Double_x4 *x, int lane, const Fixed_Float<L> &value,
               int exponent)
{
  Wide_Digits<L> d;
  d.pack(value, exponent);
  for(int i = 0; i < d.count; ++i)
    x[i].v[lane] = d.v[i];
}

// After the biases cancel, each signed digit sum including the carry
// fits in int64_t for 3*n*count*2^bits < 2^64. A high part has magnitude
// below 2^bits and a low part at most half that. Each column loses at
// most 1.5*count+4 final digit units per term. The last retained diagonal
// omits at most count half-digits. Later diagonals cost at most count+1,
// input truncation two. Allow six spare bits beyond the guard word.
template <int L> bool supported(int n)
{
  using D = Wide_Digits<L>;
  static_assert(3 * D::count + 8 <= 128);
  return n > 0 && 3LL * n * D::count < (1LL << (64 - D::bits))
         && std::fegetround() == FE_TONEAREST;
}

// Digit sums of a dot product of any length. Each piece of the terms is short
// enough for 64 bits and for the first cache. Carries leave each digit below
// 2^bits before the next piece is added.
template <int L> struct Long_Sums
{
  using D = Wide_Digits<L>;
  static constexpr int terms = 32;
  static_assert(3LL * terms * D::count + 1 < (1LL << (64 - D::bits)));
  int64_t digits[D::count][4] = {}, above[4] = {};

  void add(const Double_x4 *x, const D *y, int n)
  {
    int64_t sums[D::count][4];
    bands<0>(x, y, n, sums);
    for(int l = 0; l < 4; ++l)
      {
        int64_t carry = 0;
        for(int i = D::count - 1; i >= 0; --i)
          {
            const int64_t t = digits[i][l] + sums[i][l] + carry;
            carry = t >> D::bits;
            digits[i][l] = t & int64_t(D::mask);
          }
        above[l] += carry;
      }
  }
};

// subtract_product(), four rows at a time. ex and ey are the largest exponents
// in each row and each column. x and y are the digits in these units.
template <int L, class Row, class Column, class Initial, class Store>
void subtract(int n, int rows, int cols, Row row, Column col, Initial initial,
              Store store)
{
  using D = Wide_Digits<L>;
  constexpr int count = D::count;

  constexpr int terms = Long_Sums<L>::terms;
  Double_x4 x[terms * count] = {};
  std::vector<D> y(n * cols);
  auto exponent = [n](const Fixed_Float<L> *v) {
    int e = zero_exponent;
    for(int k = 0; k < n; ++k)
      e = std::max(e, v[k].exponent);
    return e;
  };
  std::vector<int> ey(cols);
  for(int j = 0; j < cols; ++j)
    {
      const auto *v = col(j);
      ey[j] = exponent(v);
      for(int k = 0; k < n; ++k)
        y[j * n + k].pack(v[k], ey[j]);
    }
  std::vector<Long_Sums<L>> sums(cols);
  for(int i = 0; i < rows; i += 4)
    {
      int ex[4] = {};
      const int lanes = std::min(4, rows - i);
      for(int l = 0; l < lanes; ++l)
        ex[l] = exponent(row(i + l));
      std::fill(sums.begin(), sums.end(), Long_Sums<L>());
      for(int first = 0; first < n; first += terms)
        {
          const int num_terms = std::min(terms, n - first);
          for(int l = 0; l < lanes; ++l)
            {
              const auto *v = row(i + l) + first;
              for(int k = 0; k < num_terms; ++k)
                pack_lane(x + k * count, l, v[k], ex[l]);
            }
          for(int j = 0; j < cols; ++j)
            sums[j].add(x, &y[j * n + first], num_terms);
        }
      for(int j = 0; j < cols; ++j)
        for(int l = 0; l < lanes; ++l)
          {
            const auto *a = row(i + l), *b = col(j);
            const Fixed_Float<L> c = initial(i + l, j);
            store(i + l, j,
                  finish(a, b, n, c, sums[j].digits, l, int64_t(ex[l]) + ey[j],
                         sums[j].above[l]));
          }
    }
}
// Solve four columns at a time. The completed part of each column
// stays packed until a new maximum raises its exponent. x, y, ex and ey as in
// subtract(), with the rows of the factor in y.
template <int L, class Scale>
void triangular(int n, int cols, const Fixed_Float<L> *factor,
                Fixed_Float<L> *z, Scale scale)
{
  using D = Wide_Digits<L>;
  constexpr int count = D::count;
  std::vector<D> y(n * (n - 1) / 2);
  std::vector<int> ey(n, zero_exponent);
  for(int i = 1; i < n; ++i)
    {
      const Fixed_Float<L> *b = factor + i * n;
      for(int k = 0; k < i; ++k)
        ey[i] = std::max(ey[i], b[k].exponent);
      for(int k = 0; k < i; ++k)
        y[i * (i - 1) / 2 + k].pack(b[k], ey[i]);
    }
  std::vector<Double_x4> x(n * count);
  for(int j = 0; j < cols; j += 4)
    {
      const int lanes = std::min(4, cols - j);
      int ex[4] = {zero_exponent, zero_exponent, zero_exponent, zero_exponent};
      for(int i = 0; i < n; ++i)
        {
          const Fixed_Float<L> *b = factor + i * n;
          int64_t sums[count][4];
          if(i)
            bands<0>(x.data(), y.data() + i * (i - 1) / 2, i, sums);
          for(int l = 0; l < lanes; ++l)
            {
              Fixed_Float<L> *v = z + (j + l) * n;
              const auto r
                = i ? finish(v, b, i, v[i], sums, l, int64_t(ex[l]) + ey[i])
                    : v[i];
              v[i] = scale(i, r);
              if(v[i].exponent > ex[l])
                {
                  ex[l] = v[i].exponent;
                  for(int k = 0; k < i; ++k)
                    pack_lane(x.data() + k * count, l, v[k], ex[l]);
                }
              pack_lane(x.data() + i * count, l, v[i], ex[l]);
            }
        }
    }
}

}
#endif

// row(i) and col(j) point to contiguous vectors of length n. The initial
// value may alias the output. Read it before storing each element.
template <int L, class Row, class Column, class Initial, class Store>
void subtract_product(int n, int rows, int cols, Row row, Column col,
                      Initial initial, Store store)
{
#if defined(__AVX2__) && defined(__FMA__) && defined(__GNUC__)                \
  && !defined(__clang__)
  if(rows && cols && n > 0 && std::fegetround() == FE_TONEAREST)
    {
      dense_detail::subtract<L>(n, rows, cols, row, col, initial, store);
      return;
    }
#endif
  for(int j = 0; j < cols; ++j)
    for(int i = 0; i < rows; ++i)
      {
        const Fixed_Float<L> c = initial(i, j);
        store(i, j, subtract_strided_dot_upper<L>(c, row(i), 1, col(j), 1, n));
      }
}

// Forward substitution. Columns of z are contiguous. The factor is stored by
// rows of the triangular system.
template <int L, class Scale>
void triangular_solve(int n, int cols, const Fixed_Float<L> *factor,
                      Fixed_Float<L> *z, Scale scale)
{
#if defined(__AVX2__) && defined(__FMA__) && defined(__GNUC__)                \
  && !defined(__clang__)
  if(cols && dense_detail::supported<L>(n))
    {
      dense_detail::triangular<L>(n, cols, factor, z, scale);
      return;
    }
#endif
  for(int j = 0; j < cols; ++j)
    {
      auto v = z + size_t(j) * n;
      for(int i = 0; i < n; ++i)
        v[i] = scale(i, subtract_strided_dot_upper<L>(
                          v[i], factor + size_t(i) * n, 1, v, 1, i));
    }
}
}
}
