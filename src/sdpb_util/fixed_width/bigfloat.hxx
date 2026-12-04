// Conversions between El::BigFloat (GMP mpf) and the
// fixed-width floats fastsolve::F<L> of fp.hxx.
//
// El::BigFloat at precision P (bits) is an mpf with _mp_prec = (P + 127) / 64
// limbs, and GMP keeps up to _mp_prec + 1 limbs of each result. A kernel that
// should be at least as accurate as El's at P uses F<L> with
// L = _mp_prec limbs (limbs_for_precision): 6 at 320 bits, 14 at 832.
#pragma once

#include "fp.hxx"

#include <El.hpp>

#include <cstdint>

namespace fastsolve
{
  // GMP's limb count for an mpf of `bits` bits (mpf_init2's _mp_prec)
  inline int mpf_prec_limbs(const mp_bitcnt_t bits)
  {
    return int((bits + 2 * GMP_NUMB_BITS - 1) / GMP_NUMB_BITS);
  }

  // The top L limbs of x (truncated, as GMP does)
  template <int L> inline F<L> from_bigfloat(const El::BigFloat &x)
  {
    return from_mpf<L>(x.gmp_float.get_mpf_t());
  }

  // x = a exactly, if x's precision holds L limbs (L <= x's _mp_prec, since
  // an F<L> value needs L + 1 limbs at a limb-aligned exponent and an mpf
  // keeps _mp_prec + 1); otherwise a truncated to x's precision.
  template <int L> inline void to_bigfloat(const F<L> &a, El::BigFloat &x)
  {
    mpf_ptr f = x.gmp_float.get_mpf_t();
    if(a.e == EZERO)
      {
        mpf_set_ui(f, 0);
        return;
      }
    // a = m 2^(-64 L) 2^e with e = 64 q - s, 0 <= s < 64:
    // a = (m 2^(64 - s)) 2^(-64 (L + 1)) 2^(64 q)
    const int64_t e = a.e;
    const int64_t q = (e + 63) >> 6; // ceil(e / 64)
    const int s = int(64 * q - e);
    mp_limb_t t[L + 1];
    if(s == 0)
      {
        t[0] = 0;
        for(int i = 0; i < L; ++i)
          t[i + 1] = a.m[i];
      }
    else
      {
        t[0] = a.m[0] << (64 - s);
        for(int i = 1; i < L; ++i)
          t[i] = (a.m[i] << (64 - s)) | (a.m[i - 1] >> s);
        t[L] = a.m[L - 1] >> s;
      }
    int lo = 0;
    while(t[lo] == 0)
      ++lo; // t[L] != 0: the top bit of m[L - 1] is set
    __mpf_struct view;
    view._mp_prec = L + 1;
    view._mp_size = (L + 1 - lo) * (a.s ? -1 : 1);
    view._mp_exp = q;
    view._mp_d = t + lo;
    mpf_set(f, &view);
  }
}
