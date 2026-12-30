#include "multimodular_product.hxx"

#include "blas_residues.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"

#include <algorithm>
#include <cstdint>
#include <climits>
#include <optional>

// Steps of C = A B:
// 1. Row i of A and column j of B are multiplied by 2^(bits - e), 2^e the
//    size of their largest entry, and truncated to integers below 2^bits.
// 2. The integers' residues modulo each prime. Those of A are multiplied by
//    the prime's factor in the Chinese remainder formula.
// 3. For each prime, the product of the residues, exact in double.
// 4. The integers of the product from their residues, and
//    C_ij = c_ij 2^(e_i + e_j - 2 bits).
// See blas_residues.hxx for 2 and 4.

namespace Sdpb
{
namespace
{
using Blas_Residues::Context;
using Blas_Residues::Crt_Workspace;

// Columns of B multiplied at once: bounds the memory for the residues
constexpr int columns_at_once = 256;

// The exponent of the largest entry of each row (none: a zero row)
std::vector<std::optional<long>>
row_exponents(const Simple_Matrix<BigFloat> &A)
{
  std::vector<std::optional<long>> result(A.Height());
  for(size_t l = 0; l < A.Width(); ++l)
    for(size_t i = 0; i < A.Height(); ++i)
      result[i] = std::max(result[i], binary_exponent(A(i, l).gmp_float));
  return result;
}

std::vector<std::optional<long>>
column_exponents(const Simple_Matrix<BigFloat> &B)
{
  std::vector<std::optional<long>> result(B.Width());
  for(size_t j = 0; j < B.Width(); ++j)
    for(size_t l = 0; l < B.Height(); ++l)
      result[j] = std::max(result[j], binary_exponent(B(l, j).gmp_float));
  return result;
}

// A's residues, times the primes' factors for the remainder formula:
// modulo prime p, an m x k column-major matrix at p * m * k
std::vector<int32_t>
left_residues(const Context &context, const Simple_Matrix<BigFloat> &A,
              const std::vector<std::optional<long>> &exponents,
              const long bits)
{
  const size_t m = A.Height(), size = m * A.Width();
  std::vector<int32_t> result(context.num_primes * size);
  Blas_Residues::compute_blas_residues(
    context, size,
    [&](const size_t e, long &shift) -> const __mpf_struct * {
      const size_t i = e % m, l = e / m;
      if(!exponents[i].has_value())
        return nullptr;
      shift = bits - exponents[i].value();
      return A(i, l).gmp_float.get_mpf_t();
    },
    true, result.data());
  return result;
}

// The residues of the given columns of B, k x columns.size() for each prime
void right_residues(const Context &context, const Simple_Matrix<BigFloat> &B,
                    const std::vector<int> &columns,
                    const std::vector<std::optional<long>> &exponents,
                    const long bits, std::vector<int32_t> &result)
{
  const size_t k = B.Height(), size = k * columns.size();
  result.resize(context.num_primes * size);
  Blas_Residues::compute_blas_residues(
    context, size,
    [&](const size_t e, long &shift) -> const __mpf_struct * {
      const size_t l = e % k;
      const int j = columns[e / k];
      shift = bits - exponents[j].value();
      return B(l, j).gmp_float.get_mpf_t();
    },
    false, result.data());
}

// The residues of a product, m x n for each prime, in [0, p), and for each
// entry the sum of its residues over their primes
struct Product_Residues
{
  std::vector<int32_t> residues;
  std::vector<double> quotients;
};

// The m rows of A times the selected n columns of B
void multiply_residues(const Context &context, const int m, const int n,
                       const int k, const std::vector<int32_t> &A,
                       const std::vector<int32_t> &B,
                       Product_Residues &product)
{
  const size_t size = size_t(m) * n;
  product.residues.resize(context.num_primes * size);
  product.quotients.assign(size, 0.0);
  std::vector<double> A_double(size_t(m) * k), B_double(size_t(k) * n),
    C_double(size);
  for(size_t prime = 0; prime < context.num_primes; ++prime)
    {
      std::copy_n(A.data() + prime * A_double.size(), A_double.size(),
                  A_double.data());
      std::copy_n(B.data() + prime * B_double.size(), B_double.size(),
                  B_double.data());
      Blas_Residues::dgemm_one_at_a_time(
        m, n, k, A_double.data(), m, B_double.data(), k, C_double.data(), m);
      const double p = context.primes[prime],
                   inverse_p = context.inverse_primes[prime];
      const double *__restrict c = C_double.data();
      int32_t *__restrict residues = product.residues.data() + prime * size;
      double *__restrict quotients = product.quotients.data();
      for(size_t e = 0; e < size; ++e)
        {
          const double r = Blas_Residues::mod_p(c[e], p, inverse_p);
          residues[e] = int32_t(r);
          quotients[e] += r * inverse_p;
        }
    }
}

// C(i, columns[j]) = the m x columns.size() product
void write_product(const Context &context, const Product_Residues &product,
                   const int m, const std::vector<int> &columns,
                   const std::vector<std::optional<long>> &row_exponents,
                   const std::vector<std::optional<long>> &column_exponents,
                   const long bits, Simple_Matrix<BigFloat> &C)
{
  const size_t size = size_t(m) * columns.size();
  constexpr size_t entries_at_once = 1024;
  Crt_Workspace work(context);
  for(size_t begin = 0; begin < size; begin += entries_at_once)
    {
      const size_t count = std::min(entries_at_once, size - begin);
      Blas_Residues::blas_crt_high_chunks(
        context, product.residues.data() + begin, size, count, work);
      for(size_t e = 0; e < count; ++e)
        {
          const int i = (begin + e) % m, j = columns[(begin + e) / m];
          if(!row_exponents[i].has_value())
            {
              C(i, j).Zero();
              continue;
            }
          const long shift = row_exponents[i].value()
                             + column_exponents[j].value() - 2 * bits;
          Blas_Residues::blas_crt_to_mpf(context, work.S.data() + e, count,
                                         product.quotients[begin + e], shift,
                                         work, C(i, j).gmp_float.get_mpf_t());
        }
    }
}
}

void multimodular_product(Simple_Matrix<BigFloat> &C,
                          const Simple_Matrix<BigFloat> &A,
                          const Simple_Matrix<BigFloat> &B,
                          const long guard_bits)
{
  SDPB_ASSERT(A.Width() <= INT_MAX && A.Height() <= INT_MAX
                && B.Width() <= INT_MAX,
              "Interpolation matrix too large for BLAS");
  const int k = A.Width();
  SDPB_ASSERT_EQUAL(B.Height(), A.Width());
  SDPB_ASSERT_EQUAL(C.Height(), A.Height());
  SDPB_ASSERT_EQUAL(C.Width(), B.Width());
  if(C.Height() == 0 || C.Width() == 0 || k == 0)
    {
      for(size_t j = 0; j < C.Width(); ++j)
        for(size_t i = 0; i < C.Height(); ++i)
          C(i, j).Zero();
      return;
    }

  const long bits = static_cast<long>(gmp::Precision()) + guard_bits;
  const Context &context = Blas_Residues::get_context(bits, k);
  const auto A_exponents = row_exponents(A);
  const auto B_exponents = column_exponents(B);
  const auto A_residues = left_residues(context, A, A_exponents, bits);

  std::vector<int32_t> B_residues;
  Product_Residues product;
  for(int next = 0; next < static_cast<int>(B.Width());)
    {
      // Skip zero columns of B, writing their zeros directly.
      std::vector<int> columns;
      const int m = A.Height();
      for(; next < static_cast<int>(B.Width())
            && columns.size() < columns_at_once;
          ++next)
        if(B_exponents[next].has_value())
          columns.push_back(next);
        else
          for(int i = 0; i < m; ++i)
            C(i, next).Zero();
      if(columns.empty())
        return;
      right_residues(context, B, columns, B_exponents, bits, B_residues);
      multiply_residues(context, m, columns.size(), k, A_residues, B_residues,
                        product);
      write_product(context, product, m, columns, A_exponents, B_exponents,
                    bits, C);
    }
}

bool multimodular_product_is_supported(const long guard_bits)
{
  const long bits = static_cast<long>(gmp::Precision()) + guard_bits;
  for(slong k = 1; k <= slong(1) << 24; k *= 2)
    if(!Blas_Residues::is_exact(bits, k))
      return false;
  return true;
}
}
