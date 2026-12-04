#pragma once

// The precision the solver's kernels compute at (the fixed-width stages
// read it for their limb count), apart from the precision the BigFloats are
// stored at (El::gmp::Precision()). The two are equal unless override_bits()
// is set lower; nothing in sdpb sets it yet. Values keep their storage
// precision; what a kernel returns is accurate to its own bits.

#include <El.hpp>

namespace kernel_precision
{
  // 0: the kernels compute at El::gmp::Precision()
  inline mp_bitcnt_t &override_bits()
  {
    static mp_bitcnt_t bits = 0;
    return bits;
  }
  inline mp_bitcnt_t bits()
  {
    const mp_bitcnt_t o = override_bits();
    return o > 0 && o < El::gmp::Precision() ? o : El::gmp::Precision();
  }
}
