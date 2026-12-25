#include "residues.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <cmath>

namespace Sdpb
{
// These helpers run for each matrix element and prime. The sign is random:
// integer arithmetic allows the compiler to select a value without a branch,
// which is faster.
namespace
{
// input: 0 <= residue < n, where n is the modulus.
// output: the same residue class, -n/2 < output <= n/2.
double to_signed_residue(const ulong residue, const ulong n)
{
  const slong value = residue > n / 2 ? residue - n : residue;
  return static_cast<double>(value);
}

// input: an integer, |value| <= 2^53.
// output: value modulo n, 0 <= output < n, where n is the modulus.
ulong to_unsigned_residue(const double value, const nmod_t &mod)
{
  // Through slong: on some CPUs, there is no fast conversion to ulong.
  const ulong abs_value = static_cast<slong>(std::abs(value));
  ulong abs_residue;
  NMOD_RED(abs_residue, abs_value, mod);
  const ulong negated_residue = nmod_neg(abs_residue, mod);
  return value < 0 ? negated_residue : abs_residue;
}
}

// Convert BigInt to and from residues

void bigint_to_residues(const Fmpz_BigInt &input, Fmpz_Comb &comb,
                        double *residues, const size_t stride)
{
  fmpz_multi_mod_ui(comb.residues_temp.data(), input.value, comb.comb,
                    comb.comb_temp);
  for(size_t i = 0; i < comb.num_primes; ++i)
    residues[i * stride]
      = to_signed_residue(comb.residues_temp[i], comb.primes[i]);
}

void residues_to_bigint(const double *residues, const size_t stride,
                        Fmpz_Comb &comb,
                        std::vector<mp_limb_t> &residues_buffer_temp,
                        Fmpz_BigInt &output)
{
  constexpr int sign = 1; // means that negative values are allowed
  constexpr double max_abs_residue = UWORD(1) << 53;
  const size_t num_primes = comb.num_primes;

  residues_buffer_temp.resize(num_primes);
  for(size_t prime_index = 0; prime_index < num_primes; prime_index++)
    {
      const double residue = residues[prime_index * stride];
      SDPB_ASSERT(std::abs(residue) <= max_abs_residue);
      residues_buffer_temp.at(prime_index)
        = to_unsigned_residue(residue, comb.mods.at(prime_index));
    }
  if(fmpz_cmpabs(output.value, comb.primes_product.value) >= 0)
    {
      El::BigFloat output_value;
      El::BigFloat primes_product_value;
      output.to_BigFloat(output_value);
      comb.primes_product.to_BigFloat(primes_product_value);
      SDPB_RUNTIME_ERROR(
        "restore_from_residues overflow: restored value = ", output_value,
        " exceeds product of comb primes = ", primes_product_value);
    }
  fmpz_multi_CRT_ui(output.value, residues_buffer_temp.data(), comb.comb,
                    comb.comb_temp, sign);
}
}
