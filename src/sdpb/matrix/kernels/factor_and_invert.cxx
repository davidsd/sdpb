#include "sdpb/matrix/kernels/factor_and_invert.hxx"

#include "sdpb/matrix/kernels/random_entry.hxx"

#include <climits>
#include <random>

namespace Sdpb::kernels
{
namespace
{
// Forward substitution visits the two diagonal blocks in order, with
// the update of the second from the first between them. The check on
// a single vector and the products on panels visit the same blocks.
template <int K, class Visit>
void visit_blocks(const Array_View<const Fixed_Float<K>> &T,
                  const Array_View<const Fixed_Float<K>> &inverse,
                  size_t start, size_t n, const Visit &visit)
{
  if(n <= inverse.width)
    return visit(start, start, inverse.block(start, 0, n, n));
  const size_t h = n / 2;
  visit_blocks<K>(T, inverse, start, h, visit);
  visit(start, start + h, T.block(start + h, start, n - h, h));
  visit_blocks<K>(T, inverse, start + h, n - h, visit);
}
}

template <int L>
bool factor_and_invert(const Array_View<Fixed_Float<L>> &A,
                       const Array_View<Fixed_Float<L>> &inverse,
                       const int num_digits)
{
  const size_t n = A.height;
  if(n <= loop_order)
    {
      if(!cholesky<L>(A))
        return false;
      invert_lower<L>(A, inverse);
      return true;
    }
  const size_t half = n / 2, rest = n - half;
  const bool whole = inverse.width == n;
  const auto corner_inverse
    = inverse.block(0, 0, half, std::min(half, inverse.width)),
    trailing = A.block(half, half, rest, rest),
    trailing_inverse = inverse.block(half, whole ? half : 0, rest,
                                     std::min(rest, inverse.width));
  if(!factor_and_invert<L>(A.block(0, 0, half, half), corner_inverse,
                           num_digits))
    return false;
  // T_21 = A_21 T_11^-T
  const auto below = A.block(half, 0, rest, half);
  if(corner_inverse.width < half)
    {
      Triangular_Solve products;
      visit_blocks<L>(
        A, corner_inverse, 0, half, [&](size_t from, size_t to, auto block) {
          products.push_back(
            {from, to, Residue_Matrix(Residues_Of::rows, num_digits, block)});
        });
      apply_inverse(products, Residues_Of::rows, below, product_tile_size);
    }
  else
    residue_product<L>(
      Residue_Matrix(Residues_Of::rows, num_digits,
                     Array_View<const Fixed_Float<L>>(below)),
      Residue_Matrix(Residues_Of::rows, num_digits,
                     Array_View<const Fixed_Float<L>>(corner_inverse)),
      [&](const size_t i, const size_t j, const Fixed_Float<L> &sum) {
        below(i, j) = sum;
      });
  // A_22 := A_22 - T_21 T_21^T, its lower triangle
  const Residue_Matrix below_factor(Residues_Of::rows, num_digits,
                                    Array_View<const Fixed_Float<L>>(below));
  residue_product<L + 1>(
    below_factor, below_factor,
    [&](const size_t i, const size_t j, const Fixed_Float<L + 1> &sum) {
      Fixed_Float<L> &entry = trailing(j, i);
      entry = kernels::convert<L>(kernels::convert<L + 1>(entry) - sum);
    },
    Entries::upper_triangle);
  if(!factor_and_invert<L>(trailing, trailing_inverse, num_digits))
    return false;
  if(!whole)
    return true;
  const auto below_inverse = inverse.block(half, 0, rest, half);
  // (T^-1)_21 = -T_22^-1 T_21 T_11^-1
  Array<Fixed_Float<L>> product(rest, half);
  residue_product<L>(
    below_factor,
    Residue_Matrix(Residues_Of::columns, num_digits,
                   Array_View<const Fixed_Float<L>>(corner_inverse)),
    [&](const size_t i, const size_t j, const Fixed_Float<L> &sum) {
      product(i, j) = sum;
    });
  residue_product<L>(
    Residue_Matrix(Residues_Of::rows, num_digits,
                   Array_View<const Fixed_Float<L>>(trailing_inverse)),
    Residue_Matrix(Residues_Of::columns, num_digits,
                   Array_View<const Fixed_Float<L>>(product.view())),
    [&](const size_t i, const size_t j, const Fixed_Float<L> &sum) {
      below_inverse(i, j) = -sum;
    });
  for(size_t j = half; j < n; ++j)
    for(size_t i = 0; i < half; ++i)
      inverse(i, j) = Fixed_Float<L>();
  return true;
}

namespace
{
// For the scaled triangular block T, |T| <= 1. Allow a factor n^2
// times the largest entry of its inverse, as in the factorization.
template <int K>
int64_t solution_guard_bits(const Array_View<const Fixed_Float<K>> &inverse)
{
  return int64_t(largest_abs<K>(inverse).exponent)
         + 2 * ceil_log2(inverse.height);
}

// With all digits, the entire inverse is stored. Measure v - T (T^-1 v).
template <int K>
Inverse_Check check_inverse(const Scaled_Factor<K> &scaled,
                            const std::vector<Fixed_Float<K>> &v)
{
  const auto &T = scaled.factor;
  const auto &X = scaled.inverse;
  const size_t n = T.height();
  std::vector<Fixed_Float<K>> solution(n);
  int64_t residual = zero_exponent;
  for(size_t i = 0; i < n; ++i)
    {
      solution[i] = strided_dot<K>(&X(i, 0), n, v.data(), 1, i + 1);
      residual = std::max<int64_t>(
        residual,
        subtract_strided_dot<K>(v[i], &T(i, 0), n, solution.data(), 1, i + 1)
          .exponent);
    }
  return {largest_abs<K>(X.view()).exponent, residual};
}

// v := T^-1 v and v := T^-T v. The factorization of a large block runs on all
// threads, so a check on one thread would hold them up. Each piece subtracts
// what is solved already from its rows, on several threads.
constexpr size_t rows_per_piece = 64, rows_per_task = 8;
template <int K>
void solve_lower_in_pieces(const Array_View<const Fixed_Float<K>> &T,
                           std::vector<Fixed_Float<K>> &v)
{
  const size_t n = T.height;
  for(size_t begin = 0; begin < n; begin += rows_per_piece)
    {
      const size_t end = std::min(begin + rows_per_piece, n);
      if(begin > 0)
        parallel_for_chunks(
          end - begin, rows_per_task, [&](const size_t first, const size_t m) {
            for(size_t i = begin + first; i < begin + first + m; ++i)
              v[i] = subtract_strided_dot<K>(v[i], &T(i, 0), T.ld, v.data(), 1,
                                             int(begin));
          });
      for(size_t i = begin; i < end; ++i)
        v[i] = subtract_strided_dot<K>(v[i], &T(i, begin), T.ld,
                                       v.data() + begin, 1, int(i - begin))
               / T(i, i);
    }
}
template <int K>
void solve_lower_transposed_in_pieces(
  const Array_View<const Fixed_Float<K>> &T, std::vector<Fixed_Float<K>> &v)
{
  const size_t n = T.height;
  for(size_t end = n; end > 0;)
    {
      const size_t begin = end > rows_per_piece ? end - rows_per_piece : 0;
      if(end < n)
        parallel_for_chunks(
          end - begin, rows_per_task, [&](const size_t first, const size_t m) {
            for(size_t i = begin + first; i < begin + first + m; ++i)
              v[i] = subtract_strided_dot<K>(v[i], T.column(i) + end, 1,
                                             v.data() + end, 1, int(n - end));
          });
      for(size_t i = end; i-- > begin;)
        v[i] = subtract_strided_dot<K>(v[i], T.column(i) + i + 1, 1,
                                       v.data() + i + 1, 1, int(end - i - 1))
               / T(i, i);
      end = begin;
    }
}

// T' times its computed inverse can be accurate even when T' is a poor
// factor of A'. Test the relative error of A' in the computed basis,
// w - T'^-1 A' T'^-T w, by substitution without the stored inverse.
template <int K>
Factor_Check check_factor(const Scaled_Factor<K> &scaled,
                          const std::vector<Fixed_Float<K>> &w, int64_t bits)
{
  const auto &T = scaled.factor;
  const size_t n = T.height();
  auto x = w;
  solve_lower_transposed_in_pieces<K>(T.view(), x);

  // The stored diagonal inverses give a lower bound on the size. With
  // pieces, x also samples the missing entries across pieces.
  int64_t log2_inverse_size = zero_exponent;
  visit_blocks<K>(T.view(), scaled.inverse.view(), 0, n,
                  [&](size_t from, size_t to, const auto &block) {
                    if(from == to)
                      log2_inverse_size = std::max<int64_t>(
                        log2_inverse_size, largest_abs<K>(block).exponent);
                  });
  if(scaled.inverse.width() < n)
    for(const auto &entry : x)
      log2_inverse_size = std::max<int64_t>(log2_inverse_size, entry.exponent);

  // y = T'^-1 A' x. The upper triangle holds the input, the lower T'.
  std::vector<Fixed_Float<K>> y(n);
  parallel_for_chunks(n, rows_per_task, [&](const size_t first,
                                            const size_t m) {
    for(size_t i = first; i < first + m; ++i)
      {
        y[i] = add_strided_dot<K>(scaled.input_diagonal[i] * x[i], &T(0, i), 1,
                                  x.data(), 1, int(i));
        if(i + 1 < n)
          y[i] = add_strided_dot<K>(y[i], &T(i, i + 1), n, x.data() + i + 1, 1,
                                    int(n - i - 1));
      }
  });
  solve_lower_in_pieces<K>(T.view(), y);
  for(size_t i = 0; i < n; ++i)
    y[i] = w[i] - y[i];
  const auto error = strided_dot<K>(y.data(), 1, y.data(), 1, n);
  const auto norm = strided_dot<K>(w.data(), 1, w.data(), 1, n);
  return {log2_inverse_size, !(error > kernels::ldexp(norm, -2 * bits))};
}
}

template <int K>
Checked_Precision
check_precision(const Scaled_Factor<K> &scaled, const int solver_words,
                const std::optional<Factor_Accuracy> &accuracy)
{
  std::vector<Fixed_Float<K>> v(scaled.factor.height());
  std::mt19937_64 random(1);
  for(auto &entry : v)
    entry = from_double<K>(random_entry(random));
  if(accuracy)
    {
      const auto check = check_factor(scaled, v, accuracy->S_bits);
      return {needed_precision<K>(check, *accuracy, v.size()),
              check.log2_inverse_size};
    }
  const auto check = check_inverse(scaled, v);
  return {needed_precision<K>(check, solver_words, v.size()),
          check.log2_inverse_size};
}

template <int K>
Triangular_Solve
get_inverse_residues(const Scaled_Factor<K> &scaled,
                     const int64_t log2_inverse_size,
                     const std::optional<Factor_Accuracy> &accuracy)
{
  const size_t n = scaled.factor.height();
  // In pieces a local rounding error changes the right-hand side of
  // the remaining solve. Allow for amplification by T'^-1, estimating
  // its norm from the size check. A diagonal solve contributes its
  // own error; an update is just a dot product with rows of norm <= 1.
  const int64_t propagation
    = scaled.inverse.width() < n ? log2_inverse_size + ceil_log2(n) : 0;
  Triangular_Solve products;
  visit_blocks<K>(
    scaled.factor.view(), scaled.inverse.view(), 0, n,
    [&](size_t from, size_t to, const auto &block) {
      int64_t bits = digit_bits * digits_with_guard_word<K - 1>;
      if(accuracy)
        bits
          = accuracy->P_bits + propagation
            + (from == to ? solution_guard_bits<K>(block) : 2 + ceil_log2(n));
      SDPB_ASSERT(bits >= digit_bits && bits <= INT_MAX,
                  SDPB_DEBUG_STRING(bits));
      products.push_back(
        {from, to,
         Residue_Matrix(Residues_Of::rows, Residue_Matrix::Bits{int(bits)},
                        block)});
    });
  return products;
}

// CMakeLists.txt compiles this file once for each number of words
template bool
factor_and_invert(const Array_View<Fixed_Float<SDPB_WORDS_COMPILED>> &,
                  const Array_View<Fixed_Float<SDPB_WORDS_COMPILED>> &, int);
template Checked_Precision
check_precision(const Scaled_Factor<SDPB_WORDS_COMPILED> &, int,
                const std::optional<Factor_Accuracy> &);
template Triangular_Solve
get_inverse_residues(const Scaled_Factor<SDPB_WORDS_COMPILED> &, int64_t,
                     const std::optional<Factor_Accuracy> &);
}
