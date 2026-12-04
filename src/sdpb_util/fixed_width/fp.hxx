// Fixed-width multiprecision floats and dot-product kernels, written for a
// single-process prototype solver. Here they serve El::BigFloat kernels that
// run block-local inside the distributed solver (see
// sdp_solve/SDP_Solver/run/compute_bilinear_pairings/fixed_width.cxx).
//
// F<L>: sign, exponent and an L-limb normalized mantissa, stored in place (no
// heap, no mpf temporaries). value = (-1)^s * (m / 2^(64 L)) * 2^e, with the
// top bit of m set; zero has e == EZERO and m == 0.
//
// Acc<L>: a two's-complement fixed-point accumulator of L+2 limbs anchored at
// an exponent E (L+1 fraction limbs below 2^E plus one overflow limb). Sums of
// products are formed in it without normalizing or rounding the terms one by
// one: each full 2L-limb product is shifted to the anchor and added with
// carries. With the anchor at the largest term's exponent the result is at
// least as accurate as the usual floating-point sum at 64 L bits (64 guard
// bits), and since integer addition is associative, accumulators with the
// same anchor can be merged in any order with the same result.
#pragma once

#include <gmp.h>
#include <immintrin.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

namespace fastsolve
{
  typedef uint64_t u64;
  typedef unsigned __int128 u128;
  static const int EZERO = -(1 << 29);

  template <int L> struct F
  {
    u64 m[L];
    int32_t e;
    int32_t s;
    F()
    {
      for(int i = 0; i < L; ++i)
        m[i] = 0;
      e = EZERO;
      s = 0;
    }
    bool iszero() const { return e == EZERO; }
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

  template <int L> struct Acc
  {
    static const int AL = L + 2;
    u64 a[AL];
    int64_t E;
    inline void init(int64_t E_)
    {
      E = E_;
      for(int i = 0; i < AL; ++i)
        a[i] = 0;
    }
    // buf[0..2L-1]: mantissa of a value buf / 2^(128 L) * 2^ex;
    // buf[2L..3L] must be zero. Requires ex <= E.
    inline __attribute__((always_inline)) void
    add_buf(const u64 *buf, int64_t d, int neg)
    {
      const int q = int(d >> 6), r = int(d & 63);
      const u64 *src = buf + (L - 1) + q;
      const u64 mask = -(u64)neg;
      unsigned char c = (unsigned char)neg;
#pragma GCC unroll 16
      for(int j = 0; j <= L; ++j)
        {
          const u64 w = (src[j] >> r) | ((src[j + 1] << 1) << (63 - r));
          c = _addcarry_u64(c, a[j], w ^ mask, (unsigned long long *)&a[j]);
        }
      _addcarry_u64(c, a[L + 1], mask, (unsigned long long *)&a[L + 1]);
    }
    inline __attribute__((always_inline)) void
    addmul(const F<L> &x, const F<L> &y, int neg = 0)
    {
      const int64_t d = E - ((int64_t)x.e + y.e);
      if(d >= 64 * (L + 1))
        return;
      u64 buf[3 * L + 1];
      mul_full<L>(x.m, y.m, buf);
#pragma GCC unroll 16
      for(int i = 2 * L; i <= 3 * L; ++i)
        buf[i] = 0;
      add_buf(buf, d, x.s ^ y.s ^ neg);
    }
    inline void add(const F<L> &x, int neg = 0)
    {
      const int64_t d = E - (int64_t)x.e;
      if(d >= 64 * (L + 1))
        return;
      u64 buf[3 * L + 1];
      for(int i = 0; i < L; ++i)
        {
          buf[i] = 0;
          buf[L + i] = x.m[i];
        }
      for(int i = 2 * L; i <= 3 * L; ++i)
        buf[i] = 0;
      add_buf(buf, d, x.s ^ neg);
    }
    // merge another accumulator with the same anchor
    inline void merge(const Acc &o)
    {
      unsigned char c = 0;
      for(int j = 0; j < AL; ++j)
        c = _addcarry_u64(c, a[j], o.a[j], (unsigned long long *)&a[j]);
    }
    inline F<L> get() const
    {
      u64 t[AL];
      const int neg = int(a[AL - 1] >> 63);
      if(neg)
        {
          unsigned char c = 1;
          for(int i = 0; i < AL; ++i)
            c = _addcarry_u64(c, ~a[i], 0, (unsigned long long *)&t[i]);
        }
      else
        for(int i = 0; i < AL; ++i)
          t[i] = a[i];
      int top = AL - 1;
      while(top >= 0 && t[top] == 0)
        --top;
      F<L> r;
      if(top < 0)
        return r;
      const int lz = __builtin_clzll(t[top]);
      r.s = neg;
      r.e = int32_t(E + 64 * (int64_t)top + 64 - lz - 64 * (L + 1));
      for(int i = 0; i < L; ++i)
        {
          const int k = top - (L - 1) + i;
          const u64 hi = k >= 0 ? t[k] : 0, lo = k >= 1 ? t[k - 1] : 0;
          r.m[i] = lz ? ((hi << lz) | (lo >> (64 - lz))) : hi;
        }
      return r;
    }
  };

  //------------------------------------------------------------------
  // scalar operations

  template <int L> static inline F<L> mul(const F<L> &a, const F<L> &b)
  {
    F<L> r;
    if(a.e == EZERO || b.e == EZERO)
      return r;
    u64 p[2 * L];
    mul_full<L>(a.m, b.m, p);
    r.s = a.s ^ b.s;
    if(p[2 * L - 1] >> 63)
      {
        for(int i = 0; i < L; ++i)
          r.m[i] = p[L + i];
        r.e = a.e + b.e;
      }
    else
      {
        for(int i = 0; i < L; ++i)
          r.m[i] = (p[L + i] << 1) | (p[L + i - 1] >> 63);
        r.e = a.e + b.e - 1;
      }
    return r;
  }
  template <int L> static inline F<L> addsub(const F<L> &a, const F<L> &b, int neg)
  {
    Acc<L> acc;
    acc.init(a.e > b.e ? a.e : b.e);
    acc.add(a);
    acc.add(b, neg);
    return acc.get();
  }
  template <int L> static inline F<L> operator+(const F<L> &a, const F<L> &b)
  {
    return addsub(a, b, 0);
  }
  template <int L> static inline F<L> operator-(const F<L> &a, const F<L> &b)
  {
    return addsub(a, b, 1);
  }
  template <int L> static inline F<L> operator*(const F<L> &a, const F<L> &b)
  {
    return mul(a, b);
  }
  template <int L> static inline F<L> operator-(const F<L> &a)
  {
    F<L> r(a);
    if(r.e != EZERO)
      r.s ^= 1;
    return r;
  }
  template <int L> static inline F<L> fabs(const F<L> &a)
  {
    F<L> r(a);
    r.s = 0;
    return r;
  }
  // |a| < |b|
  template <int L> static inline bool absless(const F<L> &a, const F<L> &b)
  {
    if(a.e != b.e)
      return a.e < b.e;
    for(int i = L - 1; i >= 0; --i)
      if(a.m[i] != b.m[i])
        return a.m[i] < b.m[i];
    return false;
  }
  template <int L> static inline bool operator<(const F<L> &a, const F<L> &b)
  {
    const bool an = a.s && a.e != EZERO, bn = b.s && b.e != EZERO;
    if(an != bn)
      return an;
    return an ? absless(b, a) : absless(a, b);
  }
  template <int L> static inline bool operator>(const F<L> &a, const F<L> &b)
  {
    return b < a;
  }
  template <int L> static inline F<L> ldexp(const F<L> &a, int k)
  {
    F<L> r(a);
    if(r.e != EZERO)
      r.e += k;
    return r;
  }
  template <int L> static inline double to_double(const F<L> &a)
  {
    if(a.e == EZERO)
      return 0;
    double d = std::ldexp((double)a.m[L - 1], -64);
    if(L > 1)
      d += std::ldexp((double)a.m[L - 2], -128);
    d = std::ldexp(d, a.e);
    return a.s ? -d : d;
  }
  template <int L> static inline F<L> from_double(double v)
  {
    F<L> r;
    if(v == 0)
      return r;
    int ex;
    const double mant = std::frexp(std::fabs(v), &ex);
    r.m[L - 1] = (u64)std::ldexp(mant, 64);
    r.e = ex;
    r.s = v < 0;
    return r;
  }
  // change of width (truncation or zero padding)
  template <int L2, int L1> static inline F<L2> convert(const F<L1> &a)
  {
    F<L2> r;
    if(a.e == EZERO)
      return r;
    r.e = a.e;
    r.s = a.s;
    for(int i = 0; i < L2; ++i)
      {
        const int k = L1 - L2 + i;
        r.m[i] = k >= 0 ? a.m[k] : 0;
      }
    return r;
  }

  //------------------------------------------------------------------
  // GMP bridge (division, square root, decimal I/O): rare operations

  struct Mpf_Tmp
  {
    mpf_t a, b, c;
    Mpf_Tmp()
    {
      mpf_init2(a, 64 * 12);
      mpf_init2(b, 64 * 12);
      mpf_init2(c, 64 * 12);
    }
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
  template <int L> static inline void to_mpf(mpf_ptr f, const F<L> &a)
  {
    if(a.e == EZERO)
      {
        mpf_set_ui(f, 0);
        return;
      }
    mpf_set_prec(f, 64 * (L + 2));
    for(int i = 0; i < L; ++i)
      f->_mp_d[i] = a.m[i];
    f->_mp_size = a.s ? -L : L;
    f->_mp_exp = 0;
    if(a.e >= 0)
      mpf_mul_2exp(f, f, a.e);
    else
      mpf_div_2exp(f, f, -(long)a.e);
  }
  template <int L> static inline F<L> from_mpf(mpf_srcptr f)
  {
    F<L> r;
    const int size = f->_mp_size < 0 ? -f->_mp_size : f->_mp_size;
    if(size == 0)
      return r;
    const u64 *d = f->_mp_d;
    const int top = size - 1;
    const int lz = __builtin_clzll(d[top]);
    r.s = f->_mp_size < 0;
    r.e = int32_t(64 * (int64_t)f->_mp_exp - lz);
    for(int i = 0; i < L; ++i)
      {
        const int k = top - (L - 1) + i;
        const u64 hi = k >= 0 ? d[k] : 0, lo = k >= 1 ? d[k - 1] : 0;
        r.m[i] = lz ? ((hi << lz) | (lo >> (64 - lz))) : hi;
      }
    return r;
  }
  template <int L> static inline F<L> operator/(const F<L> &a, const F<L> &b)
  {
    Mpf_Tmp &t = mpf_tmp();
    to_mpf(t.a, a);
    to_mpf(t.b, b);
    mpf_set_prec(t.c, 64 * (L + 2));
    mpf_div(t.c, t.a, t.b);
    return from_mpf<L>(t.c);
  }
  template <int L> static inline F<L> sqrt(const F<L> &a)
  {
    Mpf_Tmp &t = mpf_tmp();
    to_mpf(t.a, a);
    mpf_set_prec(t.c, 64 * (L + 2));
    mpf_sqrt(t.c, t.a);
    return from_mpf<L>(t.c);
  }
  // decimal string -> F<L>; only the leading digits that matter are read
  template <int L> static inline F<L> from_string(const char *s, size_t n)
  {
    const int K = int(64 * (L + 1) * 0.30103) + 4;
    char buf[512];
    int o = 0, sig = 0;
    long extra = 0;
    size_t i = 0;
    bool seen_point = false, started = false;
    if(i < n && (s[i] == '-' || s[i] == '+'))
      buf[o++] = s[i++];
    for(; i < n; ++i)
      {
        const char ch = s[i];
        if(ch == '.')
          {
            seen_point = true;
            buf[o++] = ch;
          }
        else if(ch >= '0' && ch <= '9')
          {
            if(ch != '0')
              started = true;
            if(sig < K && o < 440)
              {
                buf[o++] = ch;
                if(started)
                  ++sig;
              }
            else if(!seen_point)
              ++extra;
          }
        else
          break;
      }
    long ex = 0;
    if(i < n && (s[i] == 'e' || s[i] == 'E'))
      {
        char eb[32];
        size_t l = n - i - 1;
        if(l > 30)
          l = 30;
        memcpy(eb, s + i + 1, l);
        eb[l] = 0;
        ex = strtol(eb, nullptr, 10);
      }
    o += snprintf(buf + o, 32, "e%ld", ex + extra);
    buf[o] = 0;
    Mpf_Tmp &t = mpf_tmp();
    mpf_set_prec(t.c, 64 * (L + 2));
    mpf_set_str(t.c, buf, 10);
    return from_mpf<L>(t.c);
  }
  template <int L> static inline F<L> from_string(const std::string &s)
  {
    return from_string<L>(s.data(), s.size());
  }
  template <int L> static inline std::string to_string(const F<L> &a, int digits = 0)
  {
    if(digits <= 0)
      digits = int(64 * L * 0.30103) + 1;
    Mpf_Tmp &t = mpf_tmp();
    to_mpf(t.a, a);
    std::vector<char> buf(digits + 64);
    gmp_snprintf(buf.data(), buf.size(), "%.*Fe", digits, t.a);
    return std::string(buf.data());
  }

  //------------------------------------------------------------------
  // kernels

  // (init ? *init : 0) + (neg ? -1 : 1) * sum_i x[i ix] y[i iy]
  template <int L>
  static inline F<L>
  dotk(const F<L> *x, ptrdiff_t ix, const F<L> *y, ptrdiff_t iy, int n,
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
        acc.addmul(*x, *y, neg);
        x += ix;
        y += iy;
      }
    return acc.get();
  }
  template <int L> static inline F<L> dot(const F<L> *x, const F<L> *y, int n)
  {
    return dotk<L>(x, 1, y, 1, n);
  }
}
