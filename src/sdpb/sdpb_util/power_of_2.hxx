#pragma once

#include "BigFloat.hxx"

#include <gmpxx.h>

#include <cstdint>
#include <optional>

namespace Sdpb
{
inline BigFloat power_of_2(const int64_t exponent)
{
  BigFloat result(1);
  if(exponent > 0)
    result.gmp_float <<= exponent;
  else
    result.gmp_float >>= -exponent;
  return result;
}

// x = x * 2^exponent, exactly
inline void multiply_by_power_of_2(mpf_class &x, const int64_t exponent)
{
  const auto value = x.get_mpf_t();
  if(exponent >= 0)
    mpf_mul_2exp(value, value, exponent);
  else
    mpf_div_2exp(value, value, -exponent);
}

// e such that 2^(e-1) <= |x| < 2^e; none for 0
inline std::optional<long> binary_exponent(const mpf_class &x)
{
  if(sgn(x) == 0)
    return std::nullopt;
  long exponent;
  mpf_get_d_2exp(&exponent, x.get_mpf_t());
  return exponent;
}
}
