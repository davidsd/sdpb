#pragma once

#include "Environment.hxx"
#include "assert.hxx"

namespace Sdpb
{
// Throws unless `precision`, a parameter of a library function, is the one
// that the program has set
inline void check_precision(const mp_bitcnt_t precision)
{
  const auto current = Environment::precision();
  SDPB_ASSERT(current.has_value(), "precision=", precision,
              " is not set: call Environment::set_precision(", precision,
              ") first");
  SDPB_ASSERT(current.value() == precision, "precision=", precision,
              " is not the current precision (Environment::set_precision(",
              current.value(), "))");
}
}
