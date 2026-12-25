#include "catch2/catch_amalgamated.hpp"

#include "sdpb/sdpb_util/bigint_shared_memory/fmpz/residues.hxx"
#include "test_util/diff.hxx"

#include <flint/ulong_extras.h>

#include <array>
#include <cmath>
#include <vector>

namespace Sdpb
{
using Test_Util::REQUIRE_Equal::diff;

namespace
{
struct Primes_Case
{
  flint_bitcnt_t bits;
  slong k;
  // Expected result
  size_t num_primes;
  ulong first_prime;
  ulong last_prime;
};
}

TEST_CASE("Fmpz_Comb primes")
{
  // The expected values come from a separate Python script
  const auto [bits, k, num_primes, first_prime, last_prime]
    = GENERATE(Primes_Case{1, 1, 1, 189812507, 189812507},
               Primes_Case{100, 1000, 5, 6002389, 6002369},
               // Above 200 bits, all primes are less than 1664544
               Primes_Case{200, 1, 8, 189812507, 189812341},
               Primes_Case{201, 1, 10, 1664543, 1664387},
               Primes_Case{1550, 10000, 76, 1664543, 1663289},
               Primes_Case{1550, 1000000, 89, 189799, 188791},
               Primes_Case{2100, 1000000000, 170, 5987, 4519});
  CAPTURE(bits, k);

  const Fmpz_Comb comb(bits, k);
  DIFF(comb.num_primes, num_primes);
  DIFF(comb.primes.size(), num_primes);
  DIFF(comb.primes.front(), first_prime);
  DIFF(comb.primes.back(), last_prime);

  // All primes from the first one to the last one
  std::vector<mp_limb_t> expected_primes;
  for(ulong p = first_prime; p >= last_prime; --p)
    if(n_is_prime(p))
      expected_primes.push_back(p);
  DIFF(comb.primes, expected_primes);

  Fmpz_BigInt product;
  fmpz_one(product.value);
  for(const auto p : comb.primes)
    {
      // The previous primes were not enough
      REQUIRE(fmpz_bits(product.value) <= bits);
      fmpz_mul_ui(product.value, product.value, p);
    }
  REQUIRE(fmpz_bits(product.value) > bits);
  REQUIRE(fmpz_equal(comb.primes_product.value, product.value));

  // Double represents exactly a sum of k products of two residues
  const ulong max_residue = (first_prime - 1) / 2;
  REQUIRE(max_residue * max_residue <= ((UWORD(1) << 53) - 1) / k);
}

TEST_CASE("Fmpz_Comb: not enough primes")
{
  using Catch::Matchers::ContainsSubstring;
  // One prime would be enough, but the largest one for this k is 997
  REQUIRE_THROWS_WITH(Fmpz_Comb(5, 36000000000),
                      ContainsSubstring("bits='5'")
                        && ContainsSubstring("k='36000000000'"));
}

TEST_CASE("BigInt to residues and back")
{
  const flint_bitcnt_t bits = GENERATE(100, 1550);
  const slong k = 10000;
  CAPTURE(bits);
  Fmpz_Comb comb(bits, k);
  const size_t num_primes = comb.num_primes;

  // Input: 0, +-1, +-p/2 (rounded down and up) and +-p for the first prime,
  // and +-(product of primes)/2, the largest numbers that can be restored
  Fmpz_BigInt input;
  const int sign = GENERATE(1, -1);
  const int index = GENERATE(range(0, 6));
  CAPTURE(sign, index);
  if(index == 5)
    fmpz_fdiv_q_2exp(input.value, comb.primes_product.value, 1);
  else
    {
      const ulong p = comb.primes.front();
      fmpz_set_ui(input.value,
                  std::array<ulong, 5>{0, 1, p / 2, p / 2 + 1, p}.at(index));
    }
  if(sign < 0)
    fmpz_neg(input.value, input.value);

  const size_t stride = 3;
  const double unused = 0.5;
  std::vector<double> residues(num_primes * stride, unused);
  bigint_to_residues(input, comb, residues.data(), stride);
  for(size_t i = 0; i < residues.size(); ++i)
    {
      CAPTURE(i);
      if(i % stride != 0)
        {
          DIFF(residues.at(i), unused);
          continue;
        }
      const ulong p = comb.primes.at(i / stride);
      const auto residue = static_cast<slong>(residues.at(i));
      DIFF(static_cast<double>(residue), residues.at(i));
      REQUIRE(std::abs(residue) <= static_cast<slong>(p / 2));
      // p divides (input - residue)
      Fmpz_BigInt difference;
      fmpz_sub_si(difference.value, input.value, residue);
      REQUIRE(fmpz_fdiv_ui(difference.value, p) == 0);
    }

  // Results of matrix multiplication aren't reduced modulo p:
  // restore from the same residues plus a multiple of p, up to +-2^53
  const int shift_sign = GENERATE(0, 1, -1);
  CAPTURE(shift_sign);
  const double max_double = UWORD(1) << 53;
  for(size_t i = 0; i < num_primes; ++i)
    {
      const auto p = static_cast<double>(comb.primes.at(i));
      auto &residue = residues.at(i * stride);
      residue += shift_sign * p * (std::floor(max_double / p) - 1);
      REQUIRE(std::abs(residue) <= max_double);
      REQUIRE(std::abs(residue)
              >= std::abs(shift_sign) * (max_double - 3 * p));
    }
  std::vector<mp_limb_t> buffer;
  Fmpz_BigInt output;
  residues_to_bigint(residues.data(), stride, comb, buffer, output);
  REQUIRE(fmpz_equal(output.value, input.value));
}
}
