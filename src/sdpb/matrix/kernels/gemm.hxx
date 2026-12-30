// Products of matrices of doubles, column-major, on the calling thread.
//
// The dgemm of a BLAS library takes a lock in each call for its working
// memory, so many threads that multiply small matrices wait for each other.
// Here working memory belongs to the thread.
//
// This kernel multiplies residues and digits: all sums are integers below
// 2^53, hence exact, and the order of summation doesn't matter.
//
// The factors may be stored as float, which holds a residue below 2^23 exactly
// in half the memory: with all cores at work the products of large matrices
// are held up by the memory, not by the arithmetic. The arithmetic is of
// doubles either way.
#pragma once

#include "sdpb/matrix/kernels/Scratch.hxx"

#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace Sdpb::kernels
{
namespace gemm_detail
{
#if defined(__AVX2__) && defined(__FMA__)
// A is copied into strips of this many rows, 2 registers. With 6 columns of B
// at a time the 12 sums, a column of the strip and an entry of B fit into the
// 16 registers.
constexpr size_t strip_rows = 8, strip_columns = 6;
// Terms and rows done at a time: a strip and 6 columns of B stay in the
// first-level cache, the packed part of A in half of the second-level one
constexpr size_t max_terms = 256, packed_entries = 32768;

// strip(r, l) = A(l, r) for the 8 rows r of a strip, l < k
inline void pack_transposed_strip(const size_t k, const float *A,
                                  const size_t lda, double *strip)
{
  static_assert(strip_rows == 8);
  size_t l = 0;
  for(; l + 8 <= k; l += 8, strip += 64)
    {
      // 8 x 8 numbers, transposed in three rounds of exchanges
      __m256 row[8], pair[8], four[8];
      for(int r = 0; r < 8; ++r)
        row[r] = _mm256_loadu_ps(A + l + r * lda);
      for(int r = 0; r < 8; r += 2)
        {
          pair[r] = _mm256_unpacklo_ps(row[r], row[r + 1]);
          pair[r + 1] = _mm256_unpackhi_ps(row[r], row[r + 1]);
        }
      // four[r + c]: columns c and c + 4 of rows r .. r + 3, r = 0 or 4
      for(int r = 0; r < 8; r += 4)
        for(int half = 0; half < 2; ++half)
          {
            four[r + 2 * half] = _mm256_shuffle_ps(
              pair[r + half], pair[r + half + 2], _MM_SHUFFLE(1, 0, 1, 0));
            four[r + 2 * half + 1] = _mm256_shuffle_ps(
              pair[r + half], pair[r + half + 2], _MM_SHUFFLE(3, 2, 3, 2));
          }
      const auto store = [](double *to, const __m128 x) {
        _mm256_storeu_pd(to, _mm256_cvtps_pd(x));
      };
      for(int c = 0; c < 4; ++c)
        {
          store(strip + 8 * c, _mm256_castps256_ps128(four[c]));
          store(strip + 8 * c + 4, _mm256_castps256_ps128(four[4 + c]));
          store(strip + 8 * (c + 4), _mm256_extractf128_ps(four[c], 1));
          store(strip + 8 * (c + 4) + 4,
                _mm256_extractf128_ps(four[4 + c], 1));
        }
    }
  for(; l < k; ++l, strip += 8)
    for(int r = 0; r < 8; ++r)
      strip[r] = A[l + r * lda];
}

// packed: rows 0 .. m - 1 of A, or columns of it if transposed, in strips.
// Missing rows are 0
template <bool transposed, class T>
void pack(const size_t m, const size_t k, const T *A, const size_t lda,
          double *packed)
{
  for(size_t i = 0; i < m; i += strip_rows, packed += strip_rows * k)
    {
      const size_t rows = std::min(strip_rows, m - i);
      if(rows < strip_rows)
        std::fill_n(packed, strip_rows * k, 0.0);
      if constexpr(transposed)
        {
          if constexpr(std::is_same_v<T, float>)
            if(rows == strip_rows)
              {
                pack_transposed_strip(k, A + i * lda, lda, packed);
                continue;
              }
          for(size_t r = 0; r < rows; ++r)
            {
              const T *from = A + (i + r) * lda;
              for(size_t l = 0; l < k; ++l)
                packed[strip_rows * l + r] = from[l];
            }
        }
      else if(rows == strip_rows)
        for(size_t l = 0; l < k; ++l)
          std::copy_n(A + i + l * lda, strip_rows, packed + strip_rows * l);
      else
        for(size_t l = 0; l < k; ++l)
          std::copy_n(A + i + l * lda, rows, packed + strip_rows * l);
    }
}

// C := alpha (strip) B + beta C for the first `rows` rows of a strip and
// `columns` columns. With overwrite, C is not read. The sums must stay in
// registers: GCC 10 writes them to memory after every term, at half the speed,
// if they are an array or if a function that isn't inlined takes them by
// reference.
template <int columns, bool overwrite>
void multiply_strip(const size_t k, const double alpha, const double *strip,
                    const double *B, const size_t ldb, const double beta,
                    double *C, const size_t ldc, const size_t rows)
{
  struct Sum
  {
    __m256d upper = _mm256_setzero_pd(), lower = _mm256_setzero_pd();
  };
  Sum s0, s1, s2, s3, s4, s5;
  for(size_t l = 0; l < k; ++l)
    {
      const __m256d upper = _mm256_loadu_pd(strip + strip_rows * l),
                    lower = _mm256_loadu_pd(strip + strip_rows * l + 4);
      const auto add
        = [&](Sum & s, const size_t j) __attribute__((always_inline))
      {
        const __m256d b = _mm256_broadcast_sd(B + l + j * ldb);
        s.upper = _mm256_fmadd_pd(upper, b, s.upper);
        s.lower = _mm256_fmadd_pd(lower, b, s.lower);
      };
      add(s0, 0);
      if constexpr(columns > 1)
        add(s1, 1);
      if constexpr(columns > 2)
        add(s2, 2);
      if constexpr(columns > 3)
        add(s3, 3);
      if constexpr(columns > 4)
        add(s4, 4);
      if constexpr(columns > 5)
        add(s5, 5);
    }

  const __m256d factor = _mm256_set1_pd(alpha), old = _mm256_set1_pd(beta);
  alignas(32) static const int64_t ones[16]
    = {-1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0};
  const auto store_half = [&](const __m256d sum, double *c, const size_t row)
    __attribute__((always_inline))
  {
    if(rows == strip_rows)
      _mm256_storeu_pd(
        c, overwrite ? _mm256_mul_pd(factor, sum)
                     : _mm256_fmadd_pd(
                         factor, sum, _mm256_mul_pd(old, _mm256_loadu_pd(c))));
    else
      {
        const __m256i mask = _mm256_loadu_si256(
          reinterpret_cast<const __m256i *>(ones + strip_rows - rows + row));
        _mm256_maskstore_pd(
          c, mask,
          overwrite
            ? _mm256_mul_pd(factor, sum)
            : _mm256_fmadd_pd(
                factor, sum, _mm256_mul_pd(old, _mm256_maskload_pd(c, mask))));
      }
  };
  const auto store
    = [&](const Sum s, const size_t j) __attribute__((always_inline))
  {
    store_half(s.upper, C + j * ldc, 0);
    if(rows > 4)
      store_half(s.lower, C + j * ldc + 4, 4);
  };
  store(s0, 0);
  if constexpr(columns > 1)
    store(s1, 1);
  if constexpr(columns > 2)
    store(s2, 2);
  if constexpr(columns > 3)
    store(s3, 3);
  if constexpr(columns > 4)
    store(s4, 4);
  if constexpr(columns > 5)
    store(s5, 5);
}

template <bool overwrite>
void multiply_strip(const size_t columns, const size_t k, const double alpha,
                    const double *strip, const double *B, const size_t ldb,
                    const double beta, double *C, const size_t ldc,
                    const size_t rows)
{
  const auto run = [&](auto count) {
    multiply_strip<decltype(count)::value, overwrite>(k, alpha, strip, B, ldb,
                                                      beta, C, ldc, rows);
  };
  switch(columns)
    {
    case 1: return run(std::integral_constant<int, 1>());
    case 2: return run(std::integral_constant<int, 2>());
    case 3: return run(std::integral_constant<int, 3>());
    case 4: return run(std::integral_constant<int, 4>());
    case 5: return run(std::integral_constant<int, 5>());
    default: return run(std::integral_constant<int, 6>());
    }
}

#endif

template <bool transposed, class T, class U>
void multiply(const size_t m, const size_t n, const size_t k,
              const double alpha, const T *A, const size_t lda, const U *B,
              const size_t ldb, const double beta, double *C, const size_t ldc)
{
  if(m == 0 || n == 0)
    return;
  // Empty factors can have null data pointers.
  if(k == 0)
    {
      for(size_t j = 0; j < n; ++j)
        for(size_t i = 0; i < m; ++i)
          C[i + j * ldc] = beta == 0 ? 0 : beta * C[i + j * ldc];
      return;
    }
#if defined(__AVX2__) && defined(__FMA__)
  const size_t max_k = std::min(k, max_terms),
               max_m = std::min(
                 m, std::max(packed_entries / max_k / strip_rows * strip_rows,
                             strip_rows)),
               padded = (max_m + strip_rows - 1) / strip_rows * strip_rows;
  Scratch scratch;
  double *packed = scratch.get<double>(padded * max_k);
  constexpr bool convert = !std::is_same_v<U, double>;
  double *converted
    = convert ? scratch.get<double>(strip_columns * max_k) : nullptr;
  size_t l = 0;
  do
    {
      const size_t terms = std::min(max_k, k - l);
      const double scale = l == 0 ? beta : 1;
      for(size_t i = 0; i < m; i += max_m)
        {
          const size_t height = std::min(max_m, m - i);
          pack<transposed>(height, terms,
                           transposed ? A + i * lda + l : A + i + l * lda, lda,
                           packed);
          for(size_t j = 0; j < n; j += strip_columns)
            {
              const size_t columns = std::min(strip_columns, n - j);
              const double *b;
              size_t ld_b;
              if constexpr(convert)
                {
                  for(size_t c = 0; c < columns; ++c)
                    std::copy_n(B + l + (j + c) * ldb, terms,
                                converted + terms * c);
                  b = converted;
                  ld_b = terms;
                }
              else
                {
                  b = B + l + j * ldb;
                  ld_b = ldb;
                }
              for(size_t r = 0; r < height; r += strip_rows)
                {
                  const size_t rows = std::min(strip_rows, height - r);
                  const double *strip = packed + r * terms;
                  double *to = C + i + r + j * ldc;
                  if(scale == 0)
                    multiply_strip<true>(columns, terms, alpha, strip, b, ld_b,
                                         0, to, ldc, rows);
                  else
                    multiply_strip<false>(columns, terms, alpha, strip, b,
                                          ld_b, scale, to, ldc, rows);
                }
            }
        }
      l += terms;
  } while(l < k);
#else
  for(size_t j = 0; j < n; ++j)
    for(size_t i = 0; i < m; ++i)
      {
        // Convert before multiplying. A float cannot hold the product.
        double sum = 0;
        for(size_t l = 0; l < k; ++l)
          sum += double(transposed ? A[l + i * lda] : A[i + l * lda])
                 * double(B[l + j * ldb]);
        double &entry = C[i + j * ldc];
        entry = beta == 0 ? alpha * sum : alpha * sum + beta * entry;
      }
#endif
}
}

// C := alpha A B + beta C, A is m x k. With beta = 0, C is not read. T, U:
// double or float
template <class T, class U>
void gemm(const size_t m, const size_t n, const size_t k, const double alpha,
          const T *A, const size_t lda, const U *B, const size_t ldb,
          const double beta, double *C, const size_t ldc)
{
  gemm_detail::multiply<false>(m, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
}

// C := alpha A^T B + beta C, A is k x m
template <class T, class U>
void gemm_transposed(const size_t m, const size_t n, const size_t k,
                     const double alpha, const T *A, const size_t lda,
                     const U *B, const size_t ldb, const double beta,
                     double *C, const size_t ldc)
{
  gemm_detail::multiply<true>(m, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
}
}
