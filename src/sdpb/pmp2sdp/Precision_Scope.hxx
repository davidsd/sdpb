#pragma once

#include "sdpb/sdpb_util/Environment.hxx"

#include <gmpxx.h>

namespace Sdpb
{
// Another precision for the numbers that are made while this exists
class Precision_Scope
{
public:
  explicit Precision_Scope(const mp_bitcnt_t precision)
      : previous(Environment::precision().value())
  {
    Environment::set_precision(precision);
  }
  ~Precision_Scope() { Environment::set_precision(previous); }
  Precision_Scope(const Precision_Scope &) = delete;
  Precision_Scope &operator=(const Precision_Scope &) = delete;

private:
  mp_bitcnt_t previous;
};
}
