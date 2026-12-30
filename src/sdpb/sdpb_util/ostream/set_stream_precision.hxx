#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"
#include <cmath>
#include <iostream>

namespace Sdpb
{
inline void set_stream_precision(std::ostream &os)
{
  // This is the same formula as used by std::numeric_limits::max_digits10
  os.precision(std::ceil(gmp::Precision() * std::log10(2.0)) + 1);
}
}
