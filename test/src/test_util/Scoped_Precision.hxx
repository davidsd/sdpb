#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"

namespace Test_Util
{
// Restores the precision of new Sdpb::BigFloats at the end of a test, also if
// the test fails. Elemental doesn't know of a change: with another precision
// its numbers would write outside of their memory.
class Scoped_Precision
{
  const mp_bitcnt_t old_precision = Sdpb::gmp::Precision();

public:
  Scoped_Precision() = default;
  Scoped_Precision(const Scoped_Precision &) = delete;
  Scoped_Precision &operator=(const Scoped_Precision &) = delete;
  ~Scoped_Precision() { mpf_set_default_prec(old_precision); }
};
}
