#include "Fmpz_Comb.hxx"

#include "sdpb/sdpb_util/assert.hxx"

#include <flint/ulong_extras.h>

#include <algorithm>

namespace Sdpb
{
namespace
{
// All primes must be less than this number.
//
// Residues modulo p are stored as doubles between -(p-1)/2 and (p-1)/2.
// A sum of k products of two residues must be below 2^53:
// then double represents it exactly.
ulong primes_upper_bound(const flint_bitcnt_t bits, const slong k)
{
  SDPB_ASSERT(k > 0, SDPB_DEBUG_STRING(k));
  constexpr ulong max_sum = (UWORD(1) << 53) - 1;
  const ulong max_residue = n_sqrt(max_sum / k);
  const ulong bound = 2 * max_residue + 2;

  // The product of three different primes below this number is less than 2^62:
  // then FLINT handles three primes at once, in one machine word.
  // With few primes, this doesn't matter.
  constexpr ulong three_primes_bound = 1664544;
  return bits > 200 ? std::min(bound, three_primes_bound) : bound;
}

// Largest allowed primes in descending order,
// as many as needed for a product with more than the given number of bits.
std::vector<mp_limb_t> find_primes(const flint_bitcnt_t bits, const slong k,
                                   Fmpz_BigInt &primes_product)
{
  // The limit is far from any practical case:
  // e.g. for k = 10^9, it allows a product of 7000 bits.
  constexpr ulong min_prime = 1000;

  std::vector<mp_limb_t> primes;
  fmpz_one(primes_product.value);
  for(ulong p = primes_upper_bound(bits, k) - 1;
      primes.empty() || fmpz_bits(primes_product.value) <= bits; --p)
    {
      SDPB_ASSERT(p >= min_prime,
                  "Not enough primes for multiplying big integer matrices:",
                  SDPB_DEBUG_STRING(bits), SDPB_DEBUG_STRING(k));
      if(n_is_prime(p))
        {
          primes.push_back(p);
          fmpz_mul_ui(primes_product.value, primes_product.value, p);
        }
    }
  return primes;
}
}

Fmpz_Comb::Fmpz_Comb(const flint_bitcnt_t bits, const slong k)
    : primes(find_primes(bits, k, primes_product)),
      num_primes(primes.size()),
      mods(num_primes),
      residues_temp(num_primes)
{
  for(size_t i = 0; i < num_primes; ++i)
    nmod_init(&mods.at(i), primes.at(i));

  fmpz_comb_init(comb, primes.data(), num_primes);
  fmpz_comb_temp_init(comb_temp, comb);
}

Fmpz_Comb::Fmpz_Comb(const flint_bitcnt_t Abits, const flint_bitcnt_t Bbits,
                     const int sign, const slong k)
    : Fmpz_Comb(Abits + Bbits + FLINT_BIT_COUNT(k) + sign, k)
{}

Fmpz_Comb::~Fmpz_Comb()
{
  fmpz_comb_temp_clear(comb_temp);
  fmpz_comb_clear(comb);
}
}
