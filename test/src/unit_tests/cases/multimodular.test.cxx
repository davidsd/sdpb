#include "sdpb/pmp2sdp/Precision_Scope.hxx"
#include "sdpb/pmp2sdp/multimodular/blas_residues.hxx"
#include "sdpb/pmp2sdp/multimodular/multimodular_product.hxx"
#include "sdpb/sdpb_util/log2_abs.hxx"
#include "unit_tests/util/util.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <gmpxx.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <vector>

namespace Sdpb
{
namespace
{
using Matrix = Simple_Matrix<BigFloat>;
constexpr double minus_infinity = -std::numeric_limits<double>::infinity();

// x 2^exponent
BigFloat shifted(const BigFloat &x, const long exponent)
{
  BigFloat result(x);
  auto *const f = result.gmp_float.get_mpf_t();
  if(exponent >= 0)
    mpf_mul_2exp(f, f, exponent);
  else
    mpf_div_2exp(f, f, -exponent);
  return result;
}

// Entries of very different sizes in the rows and columns
Matrix random_scaled(const int height, const int width, const int bits_per_row,
                     const int bits_per_column)
{
  Matrix result(height, width);
  for(int j = 0; j < width; ++j)
    for(int i = 0; i < height; ++i)
      result(i, j) = shifted(BigFloat(Test_Util::random_bigfloat().gmp_float),
                             bits_per_row * (i % 7) - bits_per_column * j);
  return result;
}

double max_log2(const int size, const std::function<BigFloat(int)> &x)
{
  double result = minus_infinity;
  for(int i = 0; i < size; ++i)
    result = std::max(result, log2_abs(x(i)));
  return result;
}

bool same_bits(const Matrix &a, const Matrix &b)
{
  for(size_t j = 0; j < a.Width(); ++j)
    for(size_t i = 0; i < a.Height(); ++i)
      if(a(i, j) != b(i, j))
        return false;
  return a.Height() == b.Height() && a.Width() == b.Width();
}

mpz_class power_of_2(const long exponent)
{
  mpz_class result = 1;
  result <<= exponent;
  return result;
}
}

TEST_CASE("residues of fixed-point integers")
{
  if(mpi::Rank() != 0)
    return;
  const long bits = GENERATE(110, 448, 832);
  const auto &context = Blas_Residues::get_context(bits, 1);
  CAPTURE(bits, context.num_primes);
  // More than one batch of 2048
  const size_t n = 2500;
  const long shift = bits;
  std::vector<BigFloat> values;
  for(size_t e = 0; e < n; ++e)
    values.push_back(shifted(BigFloat(Test_Util::random_bigfloat().gmp_float),
                             -static_cast<long>(e % 200)));
  values[5] = 0;

  const bool multiply_by_u = GENERATE(false, true);
  std::vector<int32_t> residues(n * context.num_primes);
  Blas_Residues::compute_blas_residues(
    context, n,
    [&](const size_t e, long &element_shift) {
      element_shift = shift;
      return values[e].gmp_float.get_mpf_t();
    },
    multiply_by_u, residues.data());

  size_t num_wrong = 0;
  for(size_t e = 0; e < n; ++e)
    {
      const mpz_class integer(shifted(values[e], shift).gmp_float);
      for(size_t p = 0; p < context.num_primes; ++p)
        {
          const auto prime = static_cast<unsigned long>(context.primes[p]);
          mpz_class expected = integer;
          if(multiply_by_u)
            expected *= static_cast<unsigned long>(context.u[p]);
          const long residue = residues[e + n * p];
          if(std::abs(residue) > static_cast<long>(prime + 1) / 2
             || !mpz_divisible_ui_p(mpz_class(expected - residue).get_mpz_t(),
                                    prime))
            ++num_wrong;
        }
    }
  REQUIRE(num_wrong == 0);
}

// Powers of 2 and their neighbors: there an error in the lowest limbs that
// are kept changes all others.
TEST_CASE("integers from their residues")
{
  if(mpi::Rank() != 0)
    return;
  const long precision = GENERATE(768, 1024);
  const long bits = precision + 64;
  const auto &context = Blas_Residues::get_context(bits, 1);
  CAPTURE(precision, context.num_primes, context.t0);
  REQUIRE(context.t0 > 0);

  std::vector<mpz_class> integers{0, 1, -1, 3};
  for(const long exponent :
      {2 * bits - 2, 2 * bits - 65, 2 * bits - 128, bits,
       static_cast<long>(Blas_Residues::chunk_bits) * context.t0 + 64})
    for(const int sign : {1, -1})
      for(const int d : {0, 1, -1})
        integers.push_back(sign * power_of_2(exponent) + d);
  const size_t n = integers.size();

  std::vector<int32_t> residues(n * context.num_primes);
  std::vector<double> quotients(n, 0);
  for(size_t p = 0; p < context.num_primes; ++p)
    for(size_t e = 0; e < n; ++e)
      {
        const auto prime = static_cast<unsigned long>(context.primes[p]);
        const mpz_class product
          = integers[e] * static_cast<unsigned long>(context.u[p]);
        const auto residue = mpz_fdiv_ui(product.get_mpz_t(), prime);
        residues[e + n * p] = static_cast<int32_t>(residue);
        quotients[e]
          += static_cast<double>(residue) * context.inverse_primes[p];
      }
  Blas_Residues::Crt_Workspace work(context);
  Blas_Residues::blas_crt_high_chunks(context, residues.data(), n, n, work);

  // The bound of blas_residues.hxx
  const mpz_class absolute_bound
    = 2 * mpz_class(context.num_primes)
      * power_of_2(21 + Blas_Residues::chunk_bits * context.t0);
  const mp_bitcnt_t exact_precision = 2 * bits + 128;
  for(size_t e = 0; e < n; ++e)
    {
      CAPTURE(e);
      mpf_class value(1, precision);
      Blas_Residues::blas_crt_to_mpf(context, work.S.data() + e, n,
                                     quotients[e], 0, work, value.get_mpf_t());
      const mpf_class exact(integers[e], exact_precision);
      mpf_class bound(abs(exact), exact_precision);
      mpf_div_2exp(bound.get_mpf_t(), bound.get_mpf_t(), precision);
      bound += mpf_class(absolute_bound, exact_precision);
      const mpf_class error(abs(mpf_class(value, exact_precision) - exact),
                            exact_precision);
      REQUIRE(error < bound);
    }
}

TEST_CASE("multimodular_product")
{
  if(mpi::Rank() != 0)
    return;
  const auto [m, k, n] = GENERATE(
    table<int, int, int>({{1, 1, 1}, {7, 3, 5}, {60, 64, 40}, {33, 200, 9}}));
  CAPTURE(m, k, n);
  const long guard_bits = 64;
  const auto A = random_scaled(m, k, 60, 0), B = random_scaled(k, n, 0, 25),
             C = random_scaled(m, n, 60, 25);
  Matrix result(C);
  multimodular_product(result, A, B, guard_bits);

  SECTION("error")
  {
    const Precision_Scope precision_scope(2 * gmp::Precision() + 128);
    const long precision = (gmp::Precision() - 128) / 2;
    double worst = minus_infinity;
    for(int j = 0; j < n; ++j)
      {
        const double max_B = max_log2(k, [&](const int l) { return B(l, j); });
        for(int i = 0; i < m; ++i)
          {
            BigFloat exact = 0;
            for(int l = 0; l < k; ++l)
              exact += BigFloat(A(i, l), gmp::Precision()) * B(l, j);
            const double max_A
              = max_log2(k, [&](const int l) { return A(i, l); });
            const double scale = max_A + max_B + std::log2(k);
            worst = std::max(
              worst, log2_abs(BigFloat(result(i, j), gmp::Precision()) - exact)
                       - scale);
          }
      }
    CAPTURE(worst);
    REQUIRE(worst < 2 - static_cast<double>(precision));
    // Overwrite an existing matrix.
    REQUIRE_FALSE(same_bits(result, C));
  }

  SECTION("an entry does not depend on the others")
  {
    const auto last_column = [](const Matrix &a) {
      Matrix column(a.Height(), 1);
      for(size_t i = 0; i < a.Height(); ++i)
        column(i, 0) = a(i, a.Width() - 1);
      return column;
    };
    auto column = last_column(C);
    multimodular_product(column, A, last_column(B), guard_bits);
    REQUIRE(same_bits(column, last_column(result)));
  }
}

TEST_CASE("multimodular_product overwrites zeros")
{
  if(mpi::Rank() != 0)
    return;
  Matrix A(2, 2), B(2, 3);
  A(0, 0) = A(0, 1) = 1;
  B(0, 1) = 1;
  B(1, 1) = -1;
  B(0, 2) = -2;
  auto result = random_scaled(2, 3, 0, 0);
  multimodular_product(result, A, B, 64);
  Matrix expected(2, 3);
  expected(0, 2) = -2;
  REQUIRE(same_bits(result, expected));
  multimodular_product(result, Matrix(2, 0), Matrix(0, 3), 64);
  REQUIRE(same_bits(result, Matrix(2, 3)));
}

TEST_CASE("the largest precision of multimodular_product")
{
  if(mpi::Rank() != 0)
    return;
  const long guard_bits = 64;
  {
    const Precision_Scope precision_scope(3200);
    REQUIRE(multimodular_product_is_supported(guard_bits));
  }
  {
    const Precision_Scope precision_scope(3264);
    REQUIRE_FALSE(multimodular_product_is_supported(guard_bits));
  }
}
}
