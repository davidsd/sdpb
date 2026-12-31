#include "catch2/catch_amalgamated.hpp"

#include "sdpb/pmp2sdp/multimodular/blas_residues.hxx"
#include "test_util/diff.hxx"

#include <flint/ulong_extras.h>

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

TEST_CASE("primes for interpolation")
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

  const auto primes = Blas_Residues::find_primes(bits, k);
  DIFF(primes.size(), num_primes);
  DIFF(primes.front(), first_prime);
  DIFF(primes.back(), last_prime);

  // All primes from the first one to the last one
  std::vector<mp_limb_t> expected_primes;
  for(ulong p = first_prime; p >= last_prime; --p)
    if(n_is_prime(p))
      expected_primes.push_back(p);
  DIFF(primes, expected_primes);

  mpz_class product = 1;
  for(const auto p : primes)
    {
      // The previous primes were not enough
      REQUIRE(mpz_sizeinbase(product.get_mpz_t(), 2) <= bits);
      product *= p;
    }
  REQUIRE(mpz_sizeinbase(product.get_mpz_t(), 2) > bits);

  // Double represents exactly a sum of k products of two residues
  const ulong max_residue = (first_prime - 1) / 2;
  REQUIRE(max_residue * max_residue <= ((UWORD(1) << 53) - 1) / k);
}

TEST_CASE("not enough primes for interpolation")
{
  using Catch::Matchers::ContainsSubstring;
  // One prime would be enough, but the largest one for this k is 997
  REQUIRE_THROWS_WITH(Blas_Residues::find_primes(5, 36000000000),
                      ContainsSubstring("bits='5'")
                        && ContainsSubstring("k='36000000000'"));
}
}
