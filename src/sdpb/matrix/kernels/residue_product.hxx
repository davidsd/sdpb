// C = C0 + sign A B for matrices of kernels::Fixed_Float<L>, by residues
// (Residue_Basis.hxx).
//
// Row i of A and column j of B are written as integers in units of 2^(e_i - W)
// and 2^(e_j - W), with e the largest exponent in the row or column and W is
// the number of bits in a factor. Put U = 2^(e_i + e_j). Truncating both
// factors costs less than 2 k U 2^-W in a dot of length k. The integer
// product is exact in residues. Reconstruction drops max(0, floor(W/24)-2)
// low digits of each cofactor and of -M.
// Their combined error is below (num_primes + 1) 2^22 U 2^(-W-48), before
// truncating to L words. This bound uses separate row and column maxima. It
// need not give relative accuracy even without cancellation.
#pragma once

#include "sdpb/matrix/Residues_Of.hxx"
#include "sdpb/matrix/kernels/gemm.hxx"
#include "sdpb/matrix/kernels/Array.hxx"
#include "sdpb/matrix/kernels/Residue_Basis.hxx"
#include "sdpb/matrix/kernels/Scratch.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"

#include "sdpb/matrix/kernels/Fixed_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

namespace Sdpb::kernels
{

// The digits of L words and a guard word
template <int L>
constexpr int digits_with_guard_word
  = (64 * (L + 1) + digit_bits - 1) / digit_bits;

// Longest sum of products: the inner dimension of a product
constexpr int log2_max_terms = 20;

// digits(e, t), t = 0 .. num_digits - 1, of x 2^(W - exponent), rounded
// towards zero, with the sign of x. x.e <= exponent.
template <int L>
inline void
write_digits(const Fixed_Float<L> &x, const int64_t exponent,
             const Residue_Basis &basis, double *digits, const size_t stride)
{
  const int num_digits = basis.num_digits;
  // Bit b of the integer is bit b - shift of the mantissa
  const int64_t shift
    = int64_t(basis.num_bits) - 64 * L - (exponent - x.exponent);
  if(x.is_zero() || shift <= -64 * L)
    {
      for(int t = 0; t < num_digits; ++t)
        digits[t * stride] = 0;
      return;
    }
  // the mantissa between words of zeros, so that every digit reads two words
  constexpr int pad = 2;
  u64 words[L + 2 * pad + 1] = {};
  std::memcpy(words + pad, x.mantissa, sizeof(x.mantissa));
  const double sign = x.sign ? -1.0 : 1.0;
  constexpr u64 mask = (u64(1) << digit_bits) - 1;
  constexpr int64_t last = 64 * (L + pad);
  for(int t = 0; t < num_digits; ++t)
    {
      const int64_t bit = std::min<int64_t>(
        std::max<int64_t>(digit_bits * t - shift + 64 * pad, 0), last);
      const int64_t word = bit >> 6;
      const int offset = bit & 63;
      const u64 w
        = (words[word] >> offset) | ((words[word + 1] << 1) << (63 - offset));
      digits[t * stride] = sign * double(int64_t(w & mask));
    }
}

// x(e) = sum_t digit_sums(e, t) 2^(24 t) 2^exponent, rounded towards zero, for
// count integers with |digit_sums| < 2^53. The loops over e do four entries at
// a time.
template <int L>
void read_digits(const int num_digits, const size_t count,
                 const double *digit_sums, const size_t ld_sums,
                 const int64_t exponent, Fixed_Float<L> *x)
{
  // Words of an entry's two's complement: those that the digits fill, and what
  // is carried out of the last digit
  const int digit_words = (digit_bits * num_digits + 63) / 64,
            num_words = digit_words + 1;
  const size_t padded = (count + 3) / 4 * 4;
  Scratch scratch;
  double *carry = scratch.get<double>(padded);
  u64 *words = scratch.get<u64>(padded * num_words);
  std::fill_n(carry, padded, 0.0);
  std::fill_n(words, padded * num_words, 0);

#if defined(__AVX2__) && defined(__FMA__)
  const __m256d base = _mm256_set1_pd(double(int64_t(1) << digit_bits)),
                inverse_base
                = _mm256_set1_pd(1.0 / (int64_t(1) << digit_bits));
  alignas(
    32) double last[4]; // the last entries of a column, if they aren't four
#else
  constexpr double base = double(int64_t(1) << digit_bits);
#endif
  for(int t = 0; t < num_digits; ++t)
    {
      const int bit = digit_bits * t, offset = bit & 63;
      u64 *word = words + padded * (bit >> 6);
      const bool two_words = offset > 64 - digit_bits;
      const double *sums = digit_sums + t * ld_sums;
#if defined(__AVX2__) && defined(__FMA__)
      for(size_t e = 0; e < count; e += 4)
        {
          const double *from = sums + e;
          if(e + 4 > count)
            {
              std::fill_n(last, 4, 0.0);
              std::copy_n(from, count - e, last);
              from = last;
            }
          const __m256d v
            = _mm256_add_pd(_mm256_loadu_pd(from), _mm256_loadu_pd(carry + e)),
            up = _mm256_floor_pd(_mm256_mul_pd(v, inverse_base));
          _mm256_storeu_pd(carry + e, up);
          // 0 <= digit < 2^24
          const __m256i digit = _mm256_cvtepi32_epi64(
            _mm256_cvttpd_epi32(_mm256_fnmadd_pd(up, base, v)));
          const auto put = [&](u64 *to, const __m256i bits) {
            auto *const at = reinterpret_cast<__m256i *>(to);
            _mm256_storeu_si256(at,
                                _mm256_or_si256(_mm256_loadu_si256(at), bits));
          };
          put(word + e, _mm256_slli_epi64(digit, offset));
          if(two_words)
            put(word + padded + e, _mm256_srli_epi64(digit, 64 - offset));
        }
#else
      for(size_t e = 0; e < count; ++e)
        {
          // Floor also gives a nonnegative digit for a negative sum.
          const double v = sums[e] + carry[e];
          carry[e] = std::floor(v / base);
          const auto digit = u64(v - carry[e] * base);
          word[e] |= digit << offset;
          if(two_words)
            word[padded + e] |= digit >> (64 - offset);
        }
#endif
    }

  auto *w = scratch.get<u64>(num_words);
  const int top_bit = digit_bits * num_digits, top_offset = top_bit & 63;
  for(size_t e = 0; e < count; ++e)
    {
      for(int i = 0; i < num_words; ++i)
        w[i] = words[e + padded * i];
      const int64_t above = int64_t(carry[e]);
      w[top_bit >> 6] |= u64(above) << top_offset;
      w[digit_words] = u64(top_offset ? above >> (64 - top_offset) : above);
      const u64 negative = above < 0;
      unsigned char c = negative;
      for(int i = 0; i < num_words; ++i)
        c = add_carry(c, w[i] ^ -negative, 0, w[i]);
      int top = num_words - 1;
      while(top >= 0 && w[top] == 0)
        --top;
      Fixed_Float<L> &r = x[e];
      r = Fixed_Float<L>();
      if(top < 0)
        continue;
      const int zeros = __builtin_clzll(w[top]);
      r.sign = negative;
      r.exponent = checked_exponent(exponent + 64 * int64_t(top + 1) - zeros);
      for(int i = 0; i < L; ++i)
        {
          const int k = top - (L - 1) + i;
          const u64 high = k >= 0 ? w[k] : 0, low = k >= 1 ? w[k - 1] : 0;
          r.mantissa[i]
            = zeros ? ((high << zeros) | (low >> (64 - zeros))) : high;
        }
    }
}

// A matrix ready to be a factor of products: the residues of its entries
// modulo all primes. The index that a product sums over is the inner one. A
// left factor's inner index is its column, a right factor's its row; the other
// index is the outer one, and has its own exponent. Both kinds are stored in
// the same way, so a symmetric matrix is one factor for both sides, and A one
// for A B and for C A^T.
//
// Numbers of any width can be written with any number of digits; the factors
// of one product have the same number.
class Residue_Matrix
{
public:
  size_t inner = 0, outer = 0;
  int num_bits = 0;
  // (l + inner * i, prime), about 2^22 at most and so exact in a float
  Array<float> residues;
  std::vector<int32_t> exponents; // of each outer index
  // Each outer index has its nonzero entries in begin .. end - 1
  std::vector<size_t> begin, end;

  // Most callers specify whole digits. For a partial top digit, specify
  // the width in bits explicitly.
  struct Bits
  {
    int value;
  };
  Residue_Matrix() = default;
  template <int L>
  Residue_Matrix(const Residues_Of vectors, const int num_digits,
                 const Array_View<const Fixed_Float<L>> &A)
      : Residue_Matrix(vectors, Bits{digit_bits * num_digits}, A)
  {}
  template <int L>
  Residue_Matrix(const Residues_Of vectors, const Bits bits,
                 const Array_View<const Fixed_Float<L>> &A)
      : inner(vectors == Residues_Of::rows ? A.width : A.height),
        outer(vectors == Residues_Of::rows ? A.height : A.width),
        num_bits(bits.value),
        residues(inner * outer, basis().num_primes),
        exponents(outer, zero_exponent),
        begin(outer, inner),
        end(outer, 0)
  {
    // In a product with zero inner dimension the answer is a matrix
    // of zeros. Neither factor has a first entry to take the address of.
    if(!inner)
      return;
    // About a thousand entries are worth a task, some 0.2 to 0.4 ms
    const size_t per_task
      = std::max<size_t>(1, 1024 / std::max<size_t>(1, inner));
    parallel_for_chunks(outer, per_task,
                        [&](const size_t first, const size_t count) {
                          convert(vectors, A, first, first + count);
                        });
  }
  [[nodiscard]] const Residue_Basis &basis() const
  {
    return residue_basis(num_bits, log2_max_terms);
  }

private:
  // For the outer indices first_outer .. end_outer - 1
  template <int L>
  void
  convert(const Residues_Of vectors, const Array_View<const Fixed_Float<L>> &A,
          const size_t first_outer, const size_t end_outer)
  {
    // The digits of a piece and its residues stay in the first cache
    constexpr size_t piece = 64;
    const Residue_Basis &basis = this->basis();
    const int num_primes = basis.num_primes;
    Scratch scratch;
    double *digits = scratch.get<double>(piece * basis.num_digits),
           *computed = scratch.get<double>(piece * num_primes);
    for(size_t i = first_outer; i < end_outer; ++i)
      {
        const Fixed_Float<L> *x
          = vectors == Residues_Of::rows ? &A(i, 0) : &A(0, i);
        const size_t step = vectors == Residues_Of::rows ? A.ld : 1;
        for(size_t l = 0; l < inner; ++l)
          if(!x[l * step].is_zero())
            {
              exponents[i] = std::max(exponents[i], x[l * step].exponent);
              begin[i] = std::min(begin[i], l);
              end[i] = l + 1;
            }
        for(size_t first = 0; first < inner; first += piece)
          {
            const size_t count = std::min(piece, inner - first);
            float *to = residues.data() + inner * i + first;
            if(first + count <= begin[i] || first >= end[i])
              {
                for(int p = 0; p < num_primes; ++p)
                  std::fill_n(to + residues.height() * p, count, 0.0f);
                continue;
              }
            for(size_t l = 0; l < count; ++l)
              write_digits(x[(first + l) * step], exponents[i], basis,
                           digits + l, count);
            digits_to_residues(basis, 0, num_primes, count, digits, count,
                               computed, count);
            for(int p = 0; p < num_primes; ++p)
              std::copy_n(computed + count * p, count,
                          to + residues.height() * p);
          }
      }
  }
};

// Which entries of a product are wanted. A symmetric result needs its upper
// triangle only
enum class Entries
{
  all,
  upper_triangle // i <= j
};

// A result is made in tiles, each from the first prime to the last, and each a
// task. A large tile reads its factors from memory less often, so it needs
// less work. But the products of one block wait for one another, and small
// tiles keep more threads at work on them. An upper triangle's tiles are
// narrow: what a tile computes below the diagonal is lost.
struct Tile_Size
{
  size_t height, width;
};
constexpr Tile_Size product_tile_size{32, 18};

// store(i, j, (A B)(i, j)) for rows i0 .. i1 - 1 and columns j0 .. j1 - 1, of
// which Entries::upper_triangle wants those with i <= j. If the matrix on the
// right is zero but for some rows, B has only these, and rows_of_B are their
// numbers.
template <int L, class Store>
void product_tile(const Residue_Matrix &A, const Residue_Matrix &B,
                  const size_t i0, const size_t i1, const size_t j0,
                  const size_t j1, const Store &store, const Entries entries,
                  const std::vector<int> *rows_of_B = nullptr)
{
  const Residue_Basis &basis = A.basis();
  const int H = basis.num_result_digits, P = basis.num_primes;
  const int64_t unit = basis.log2_unit_of_result();
  // Column j is wanted from row i0 up to here
  const auto end_row = [&](const size_t j) {
    return entries == Entries::upper_triangle ? std::min(i1, j + 1) : i1;
  };
  const auto least
    = [](const std::vector<size_t> &v, const size_t first, const size_t end) {
        return *std::min_element(v.begin() + first, v.begin() + end);
      };
  const auto most
    = [](const std::vector<size_t> &v, const size_t first, const size_t end) {
        return *std::max_element(v.begin() + first, v.begin() + end);
      };
  // Outside these inner indices all rows or all columns are zero
  const size_t begin
    = std::max(rows_of_B ? 0 : least(A.begin, i0, i1), least(B.begin, j0, j1)),
    end
    = std::min(rows_of_B ? B.inner : most(A.end, i0, i1), most(B.end, j0, j1));
  if(begin >= end)
    {
      for(size_t j = j0; j < j1; ++j)
        for(size_t i = i0; i < end_row(j); ++i)
          store(i, j, Fixed_Float<L>());
      return;
    }

  const size_t m = i1 - i0, n = j1 - j0, count = m * n;
  Scratch scratch;
  // (row, prime, column): the digits of a column need its residues modulo all
  // primes. With one prime's tile after the other they would be 36 kB apart,
  // in the same few sets of the first cache
  float *c = scratch.get<float>(count * P);
  double *c_p = scratch.get<double>(count),
         *quotients = scratch.get<double>(m),
         *sums = scratch.get<double>(m * H);
  Fixed_Float<L> *column = scratch.get<Fixed_Float<L>>(m);
  float *selected = rows_of_B ? scratch.get<float>(B.inner * m) : nullptr;
  const size_t ld_a = rows_of_B ? B.inner : A.inner;
  for(int p = 0; p < P; ++p)
    {
      const float *a = A.residues.column(p) + A.inner * i0,
                  *b = B.residues.column(p) + B.inner * j0;
      if(rows_of_B)
        {
          for(size_t i = 0; i < m; ++i)
            for(size_t l = 0; l < B.inner; ++l)
              selected[l + ld_a * i] = a[(*rows_of_B)[l] + A.inner * i];
          a = selected;
        }
      for(size_t l = begin; l < end; l += max_exact_terms)
        {
          if(l > begin)
            reduce(basis, p, count, c_p);
          gemm_transposed(m, n, std::min<size_t>(max_exact_terms, end - l), 1,
                          a + l, ld_a, b + l, B.inner, l == begin ? 0 : 1, c_p,
                          m);
        }
      reduce_with_cofactor(basis, p, count, c_p);
      for(size_t j = 0; j < n; ++j)
        std::copy_n(c_p + m * j, m, c + m * (p + P * j));
    }
  for(size_t j = j0; j < j1; ++j)
    {
      if(end_row(j) <= i0)
        continue;
      const size_t rows = end_row(j) - i0;
      std::fill_n(quotients, rows, 0.0);
      std::fill_n(sums, rows * H, 0.0);
      add_result_digits(basis, 0, P, rows, c + m * P * (j - j0), m, quotients,
                        sums, rows);
      finish_result_digits(basis, rows, quotients, sums, rows);
      read_digits<L>(H, rows, sums, rows, unit + B.exponents[j], column);
      for(size_t i = 0; i < rows; ++i)
        store(i0 + i, j, kernels::ldexp(column[i], A.exponents[i0 + i]));
    }
}

// C(i, j) = store(i, j, (A B)(i, j)). store gets the entry as an
// Fixed_Float<L>, from several threads at once. Products are usually asked for
// with one word more than their factors have, for a sum with another term.
template <int L, class Store>
void residue_product(const Residue_Matrix &A, const Residue_Matrix &B,
                     const Store &store, const Entries entries,
                     const Tile_Size tile)
{
  // The basis of one parity can be empty, and its factors are then never made
  if(A.outer == 0 || B.outer == 0)
    return;
  SDPB_ASSERT_EQUAL(A.inner, B.inner);
  SDPB_ASSERT_EQUAL(A.num_bits, B.num_bits);
  SDPB_ASSERT(A.inner <= size_t(1) << log2_max_terms, "A sum of ", A.inner,
              " products is too long");
  struct Corner
  {
    size_t row, column;
  };
  std::vector<Corner> tiles;
  for(size_t j = 0; j < B.outer; j += tile.width)
    {
      const size_t num_rows = entries == Entries::upper_triangle
                                ? std::min({j + tile.width, A.outer, B.outer})
                                : A.outer;
      for(size_t i = 0; i < num_rows; i += tile.height)
        tiles.push_back({i, j});
    }
  parallel_pieces(tiles.size(), [&](const size_t t) {
    const auto [i, j] = tiles[t];
    const size_t j_end = std::min(j + tile.width, B.outer),
                 i_end
                 = std::min(i + tile.height, entries == Entries::upper_triangle
                                               ? std::min(j_end, A.outer)
                                               : A.outer);
    product_tile<L>(A, B, i, i_end, j, j_end, store, entries);
  });
}
template <int L, class Store>
void residue_product(const Residue_Matrix &A, const Residue_Matrix &B,
                     const Store &store, const Entries entries = Entries::all)
{
  residue_product<L>(A, B, store, entries, product_tile_size);
}
}
