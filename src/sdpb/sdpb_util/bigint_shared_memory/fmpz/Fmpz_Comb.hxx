#pragma once

#include "Fmpz_BigInt.hxx"
#include "sdpb/sdpb_util/flint.hxx"

#include <boost/noncopyable.hpp>

#include <vector>

namespace Sdpb
{
// Set of primes for multiplying big integer matrices modulo each prime,
// and FLINT's precomputed data for converting big integers to residues and back
// (see residues.hxx).
struct Fmpz_Comb : boost::noncopyable
{
  fmpz_comb_t comb{};
  fmpz_comb_temp_t comb_temp{};
  Fmpz_BigInt primes_product;
  // In descending order. Initialized together with primes_product
  std::vector<mp_limb_t> primes;
  size_t num_primes;
  // Precomputed data for reduction modulo each prime
  std::vector<nmod_t> mods;
  // Output buffer for fmpz_multi_mod_ui()
  std::vector<mp_limb_t> residues_temp;

  Fmpz_Comb() = delete;
  // Primes for calculating a matrix product A B.
  // k: number of terms in each sum, i.e. A.Width() = B.Height()
  // bits: enough bits for each element of A B, including the sign bit
  Fmpz_Comb(flint_bitcnt_t bits, slong k);
  // The same, with bits = Abits + Bbits + (number of bits in k) + sign.
  // Abits, Bbits: number of bits in the largest element of A and B
  // sign: 1 for signed elements. With 0, residues_to_bigint() may restore
  // a large element of A B as a negative one.
  Fmpz_Comb(flint_bitcnt_t Abits, flint_bitcnt_t Bbits, int sign, slong k);
  ~Fmpz_Comb();
};
}
