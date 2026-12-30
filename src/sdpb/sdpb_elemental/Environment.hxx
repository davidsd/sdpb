#pragma once

#include "sdpb/sdpb_util/Environment.hxx"

#include <El.hpp>

namespace Sdpb
{
// The environment of programs that compute with Elemental: spectrum,
// pmp2functions, and all that read a polynomial matrix program or convert it
// (pmp_read, pmp2sdp).
// The solver doesn't use Elemental. This folder is the bridge between the two,
// and goes when the converter uses the solver's BigFloat and Matrix.
class Elemental_Environment : public Environment
{
  El::Environment elemental;

public:
  Elemental_Environment() : Elemental_Environment(0, nullptr) {}
  Elemental_Environment(int argc, char **argv)
      : Environment(argc, argv), elemental(argc, argv)
  {}
  // For El::BigFloat too
  static void set_precision(const mp_bitcnt_t bits)
  {
    El::gmp::SetPrecision(bits);
    Environment::set_precision(bits);
  }
};
}
