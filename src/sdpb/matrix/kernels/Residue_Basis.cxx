#include "sdpb/matrix/kernels/Residue_Basis.hxx"

#include "sdpb/matrix/kernels/gemm.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <gmpxx.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <mutex>

namespace Sdpb::kernels
{
namespace
{
double balanced(const mpz_class &x, const mpz_class &p)
{
  mpz_class r;
  mpz_fdiv_r(r.get_mpz_t(), x.get_mpz_t(), p.get_mpz_t());
  if(2 * r > p)
    r -= p;
  return r.get_d();
}

// The integer nearest to v (|v| < 2^51)
inline double nearest(const double v)
{
  constexpr double magic = 6755399441055744.0; // 1.5 2^52
  return (v + magic) - magic;
}
}

Residue_Basis::Residue_Basis(const int num_bits, const int log2_sum)
    : num_bits(num_bits), num_digits((num_bits + digit_bits - 1) / digit_bits)
{
  // M > 2 |sum a b| by a margin of 2^-12, so that the quotient by M, which is
  // computed in double, is never close to a half-integer where it is rounded.
  const int bits = 2 * num_bits + log2_sum + 1;
  SDPB_ASSERT(bits >= 12 && num_bits >= digit_bits, SDPB_DEBUG_STRING(bits),
              SDPB_DEBUG_STRING(num_bits));
  const mpz_class least_M
    = (mpz_class(1) << bits) + (mpz_class(1) << (bits - 12));
  mpz_class M = 1;
  std::vector<mpz_class> prime_list;
  for(unsigned long candidate = (1ul << prime_bits) + 1; M < least_M;
      candidate += 2)
    {
      const mpz_class p(candidate);
      if(mpz_probab_prime_p(p.get_mpz_t(), 30) == 0)
        continue;
      prime_list.push_back(p);
      M *= p;
    }
  num_primes = prime_list.size();
  // sum_t digit residue < num_digits 2^24 2^22, and
  // sum_i y_i digit < (num_primes + 1) 2^22 2^23
  // residues being below 2^22 (1 + 2^-10)
  SDPB_ASSERT(num_digits <= 120 && num_primes <= 250,
              SDPB_DEBUG_STRING(num_digits), SDPB_DEBUG_STRING(num_primes));

  for(const auto &p : prime_list)
    {
      primes.push_back(p.get_d());
      inverse_primes.push_back(1 / p.get_d());
    }
  for(const auto &p : prime_list)
    {
      const mpz_class cofactor = M / p;
      mpz_class u;
      mpz_invert(u.get_mpz_t(), cofactor.get_mpz_t(), p.get_mpz_t());
      cofactors.push_back(balanced(u, p));
      for(int t = 0; t < num_digits; ++t)
        {
          const mpz_class power = mpz_class(1) << (digit_bits * t);
          digit_residues.push_back(balanced(power, p));
        }
    }

  // Keep at least 48 bits beyond the precision of a factor, or every
  // digit if shorter. The discarded cofactor tails together are below
  // (num_primes + 1) 2^22 2^(num_bits - 48) in integer units.
  num_low_dropped = std::max(0, num_bits / digit_bits - 2);
  const int all_digits = mpz_sizeinbase(M.get_mpz_t(), 2) / digit_bits + 2;
  num_result_digits = all_digits - num_low_dropped;
  result_digits.resize(size_t(num_primes + 1) * num_result_digits);
  const mpz_class base = mpz_class(1) << digit_bits;
  for(int i = 0; i <= num_primes; ++i)
    {
      mpz_class rest
        = i < num_primes ? mpz_class(M / prime_list[i]) : mpz_class(-M);
      for(int t = 0; t < all_digits; ++t)
        {
          const double digit = balanced(rest, base);
          rest = (rest - mpz_class(digit)) / base;
          if(t >= num_low_dropped)
            result_digits[i + size_t(num_primes + 1) * (t - num_low_dropped)]
              = digit;
        }
      SDPB_ASSERT(rest == 0, "Digits left over");
    }
}

const Residue_Basis &residue_basis(const int num_bits, const int log2_sum)
{
  using Key = std::pair<int, int>;
  const Key key(num_bits, log2_sum);
  // Every factor asks for its basis. With one lock for all threads they queued
  // here
  static thread_local std::map<Key, const Residue_Basis *> known;
  const Residue_Basis *&basis = known[key];
  if(!basis)
    {
      static std::mutex mutex;
      static std::map<Key, Residue_Basis> bases;
      const std::lock_guard<std::mutex> lock(mutex);
      basis = &bases.try_emplace(key, num_bits, log2_sum).first->second;
    }
  return *basis;
}

void reduce(const Residue_Basis &basis, const int prime, const size_t count,
            double *x)
{
  const double p = basis.primes[prime], inverse = basis.inverse_primes[prime];
  for(size_t e = 0; e < count; ++e)
    x[e] = std::fma(-nearest(x[e] * inverse), p, x[e]);
}

void reduce_with_cofactor(const Residue_Basis &basis, const int prime,
                          const size_t count, double *x)
{
  const double p = basis.primes[prime], inverse = basis.inverse_primes[prime],
               cofactor = basis.cofactors[prime];
  for(size_t e = 0; e < count; ++e)
    {
      const double reduced
        = std::fma(-nearest(x[e] * inverse), p, x[e]) * cofactor;
      x[e] = std::fma(-nearest(reduced * inverse), p, reduced);
    }
}

void digits_to_residues(const Residue_Basis &basis, const int first_prime,
                        const int num_primes, const size_t count,
                        const double *digits, const size_t ld_digits,
                        double *residues, const size_t ld_residues)
{
  const auto &table = basis.digit_residues;
  gemm(count, num_primes, basis.num_digits, 1, digits, ld_digits,
       table.data() + size_t(first_prime) * basis.num_digits, basis.num_digits,
       0, residues, ld_residues);
  for(int i = 0; i < num_primes; ++i)
    reduce(basis, first_prime + i, count, residues + i * ld_residues);
}

template <class Residue>
void add_result_digits(const Residue_Basis &basis, const int first_prime,
                       const int num_primes, const size_t count,
                       const Residue *residues, const size_t ld_residues,
                       double *quotients, double *digit_sums,
                       const size_t ld_sums)
{
  for(int i = 0; i < num_primes; ++i)
    {
      const double inverse = basis.inverse_primes[first_prime + i];
      const Residue *r = residues + i * ld_residues;
      for(size_t e = 0; e < count; ++e)
        quotients[e] += r[e] * inverse;
    }
  gemm(count, basis.num_result_digits, num_primes, 1, residues, ld_residues,
       basis.result_digits.data() + first_prime, basis.num_primes + 1, 1,
       digit_sums, ld_sums);
}
template void
add_result_digits(const Residue_Basis &, int, int, size_t, const double *,
                  size_t, double *, double *, size_t);
template void
add_result_digits(const Residue_Basis &, int, int, size_t, const float *,
                  size_t, double *, double *, size_t);

void finish_result_digits(const Residue_Basis &basis, const size_t count,
                          const double *quotients, double *digit_sums,
                          const size_t ld_sums)
{
  for(int t = 0; t < basis.num_result_digits; ++t)
    {
      const double digit
        = basis.result_digits[basis.num_primes
                              + size_t(basis.num_primes + 1) * t];
      double *sums = digit_sums + t * ld_sums;
      for(size_t e = 0; e < count; ++e)
        sums[e] = std::fma(nearest(quotients[e]), digit, sums[e]);
    }
}
}
