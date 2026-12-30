#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <vector>

namespace Sdpb
{
inline void truncate_precision(BigFloat &x, const mp_bitcnt_t precision)
{
  x.gmp_float.set_prec(precision);
}
inline void
truncate_precision(std::vector<BigFloat> &values, const mp_bitcnt_t precision)
{
  for(auto &x : values)
    x.gmp_float.set_prec(precision);
}
}
