// Products of matrices of long integers by residues: the arithmetic of doubles.
//
// An integer is held in base-2^24 digits. Modulo a prime p just above 2^23 it
// is a sum of (digit) x (2^(24 t) mod p), which is exact in double. A product
// of integer matrices becomes one matrix product of doubles for each prime,
// and the Chinese remainder theorem gives back the integers' digits. All three
// steps are matrix products of doubles (gemm.hxx).
//
// Everything here is independent of the width of the long numbers.
// residue_product.hxx converts between kernels::Fixed_Float<L> and digits.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace Sdpb::kernels
{
constexpr int digit_bits = 24;

// The primes are the first ones above 2^prime_bits, so n of them have a
// product just above 2^(prime_bits n). Smaller primes allow longer sums before
// a reduction, larger ones need fewer primes.
constexpr int prime_bits = 23;

// Number of products of two balanced residues whose sum is exact in double,
// with room for one reduced residue. The largest of 250 primes is below
// 2^prime_bits (1 + 2^-10), so a balanced residue is below 2^(prime_bits - 1)
// (1 + 2^-10), and the sum below 2^53 (1 - 2^-9) (1 + 2^-10)^2 < 2^53.
constexpr int max_exact_terms = (1 << (53 - 2 * (prime_bits - 1))) - 1;

// The primes and tables for sums of products a b of integers with |a|,
// |b| < 2^num_bits, when |sum a b| <= 2^(2 num_bits + log2_sum),
// give or take 2^-20 of that. log2_sum may be negative.
class Residue_Basis
{
public:
  Residue_Basis(int num_bits, int log2_sum);

  int num_bits;   // of a factor
  int num_digits; // the highest digit can be partial
  int num_primes;
  int num_low_dropped; // digits of the result that are not computed
  int num_result_digits;

  // Exponent of the lowest digit kept in a product of two scaled factors
  [[nodiscard]] int64_t log2_unit_of_result() const
  {
    return int64_t(digit_bits) * num_low_dropped - 2 * num_bits;
  }

  std::vector<double> primes, inverse_primes;
  // (digit t, prime i), column-major: 2^(24 t) mod p_i
  std::vector<double> digit_residues;
  // (M/p_i)^-1 mod p_i, balanced, M the product of all primes. The remainder
  // theorem needs it once in each product: the result gets it
  std::vector<double> cofactors;
  // (prime i, result digit t), column-major: balanced base-2^24 digits of
  // M/p_i, and in the last row those of -M
  std::vector<double> result_digits;
};

// Made once for each pair of arguments and shared by all threads
const Residue_Basis &residue_basis(int num_bits, int log2_sum);

// residues(e, i) = the balanced residue modulo prime first_prime + i of the
// integer with digits digits(e, t), for count integers. Both arrays are
// column-major with leading dimensions ld_digits and ld_residues.
void digits_to_residues(const Residue_Basis &basis, int first_prime,
                        int num_primes, size_t count, const double *digits,
                        size_t ld_digits, double *residues,
                        size_t ld_residues);

// x(e) -> its balanced residue modulo prime i, for |x| < 2^53
void reduce(const Residue_Basis &basis, int prime, size_t count, double *x);

// The same, times the prime's cofactor: for residues that were made without it
void reduce_with_cofactor(const Residue_Basis &basis, int prime, size_t count,
                          double *x);

// One batch of primes' share of the result: adds to digit_sums(e, t), and to
// quotients(e). residues are reduced. After all primes, finish_result_digits
// subtracts the multiple of M. Residue: double or float
template <class Residue>
void add_result_digits(const Residue_Basis &basis, int first_prime,
                       int num_primes, size_t count, const Residue *residues,
                       size_t ld_residues, double *quotients,
                       double *digit_sums, size_t ld_sums);
void finish_result_digits(const Residue_Basis &basis, size_t count,
                          const double *quotients, double *digit_sums,
                          size_t ld_sums);
}
