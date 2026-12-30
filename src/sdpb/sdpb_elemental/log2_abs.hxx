#pragma once

#include "sdpb/sdpb_util/log2_abs.hxx"

#include <El.hpp>

namespace Sdpb
{
inline double log2_abs(const El::BigFloat &x)
{
  return log2_abs(x.gmp_float);
}
}
