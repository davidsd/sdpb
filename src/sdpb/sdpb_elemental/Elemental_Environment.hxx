#pragma once
#include "sdpb/sdpb_util/Environment.hxx"
#include <El.hpp>

#include <algorithm>

namespace Sdpb
{
// Construct after MPI starts, and release before MPI finishes. Only
// spectrum and the tests using Elemental need this.
class Elemental_Environment : public Environment
{
  El::Environment elemental;

public:
  Elemental_Environment() : Elemental_Environment(0, nullptr) {}
  Elemental_Environment(int argc, char **argv,
                        Sigterm_Handling sigterm_handling
                        = Sigterm_Handling::none)
      : Environment(argc, argv, sigterm_handling), elemental(argc, argv)
  {}
  // Can be called again, for the parts of a conversion that need another
  // precision (Precision_Scope). Numbers that are sent over MPI must have the
  // current precision.
  static void set_precision(mp_bitcnt_t bits)
  {
    set_elemental_precision(bits);
    Environment::set_precision(bits);
  }

private:
  // El::gmp::SetPrecision() throws when it is called for the second time. This
  // does the same steps: the MPI types of Elemental's numbers have a fixed
  // number of limbs, and are made again.
  static void set_elemental_precision(const mp_bitcnt_t bits)
  {
    static bool is_first_call = true;
    if(is_first_call)
      {
        El::gmp::SetPrecision(bits);
        is_first_call = false;
        return;
      }
    if(bits == El::gmp::Precision())
      return;
    El::mpi::DestroyBigFloatFamily();
    constexpr mp_bitcnt_t min_bits = 53;
    El::gmp::num_limbs
      = (std::max(bits, min_bits) + 2 * GMP_NUMB_BITS - 1) / GMP_NUMB_BITS + 1;
    mpf_set_default_prec(bits);
    El::mpi::CreateBigFloatFamily();
  }
};
}
