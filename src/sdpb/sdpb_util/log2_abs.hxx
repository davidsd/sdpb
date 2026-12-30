#pragma once

#include "BigFloat.hxx"

#include <cmath>
#include <limits>

namespace Sdpb
{
// log2 |x| in double precision, for any exponent of x; -infinity for x = 0
inline double log2_abs(const mpf_class &x)
{
  if(sgn(x) == 0)
    return -std::numeric_limits<double>::infinity();
  long exponent;
  const double mantissa = mpf_get_d_2exp(&exponent, x.get_mpf_t());
  return static_cast<double>(exponent) + std::log2(std::abs(mantissa));
}
inline double log2_abs(const BigFloat &x)
{
  return log2_abs(x.gmp_float);
}
}
