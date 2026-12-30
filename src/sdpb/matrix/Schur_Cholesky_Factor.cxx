#include "sdpb/matrix/Schur_Cholesky_Factor.hxx"

#include "sdpb/matrix/Not_Positive_Definite.hxx"
#include "sdpb/matrix/Staircase_Matrix.hxx"
#include "sdpb/matrix/kernels/Matrix_Access.hxx"
#include "sdpb/matrix/kernels/factor_and_invert.hxx"
#include "sdpb/matrix/with_words.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>

namespace Sdpb
{
using kernels::Fixed_Float;
using kernels::Matrix_Access;

namespace
{
// The constructor checks the order once. Both permutations below
// subsequently write each destination exactly once.
void check_permutation(const std::vector<int64_t> &order, const int64_t height)
{
  SDPB_ASSERT_EQUAL(order.size(), size_t(height));
  std::vector<bool> seen(order.size());
  for(const int64_t row : order)
    {
      SDPB_ASSERT(row >= 0 && row < height && !seen.at(row),
                  SDPB_DEBUG_STRING(row), SDPB_DEBUG_STRING(height));
      seen.at(row) = true;
    }
}

// Columns of B that one task solves for
constexpr size_t columns_per_task = 144;

enum class Permutation
{
  symmetric, // rows and columns
  rows,
  undo_rows
};

Matrix permuted(const Matrix &A, const std::vector<int64_t> &order,
                const Permutation permutation)
{
  Matrix result(A.Height(), A.Width());
  with_words(A.num_words(), [&](auto words) {
    constexpr int W = decltype(words)::value;
    const auto a = Matrix_Access::read<W>(A);
    const auto b = Matrix_Access::write<W>(result);
    // Each task owns one column.
    kernels::parallel_pieces(a.width, [&](const size_t j) {
      const auto column
        = permutation == Permutation::symmetric ? size_t(order.at(j)) : j;
      for(size_t i = 0; i < a.height; ++i)
        if(permutation == Permutation::undo_rows)
          b(order.at(i), j) = a(i, j);
        else
          b(i, j) = a(order.at(i), column);
    });
  });
  return result;
}
}

Schur_Cholesky_Factor::Schur_Cholesky_Factor() = default;
Schur_Cholesky_Factor::~Schur_Cholesky_Factor() = default;
Schur_Cholesky_Factor::Schur_Cholesky_Factor(Schur_Cholesky_Factor &&) noexcept
  = default;
Schur_Cholesky_Factor &
Schur_Cholesky_Factor::operator=(Schur_Cholesky_Factor &&) noexcept
  = default;

Schur_Cholesky_Factor::Schur_Cholesky_Factor(
  const Matrix &S, std::optional<std::vector<int64_t>> order,
  const std::optional<int> first_words)
    : L(S.Height(), S.Width()), row_order(std::move(order))
{
  SDPB_ASSERT_EQUAL(S.Height(), S.Width());
  std::optional<Matrix> sorted;
  if(row_order)
    {
      check_permutation(*row_order, S.Height());
      sorted = permuted(S, *row_order, Permutation::symmetric);
    }
  with_words(S.num_words(), [&](auto words) {
    constexpr int W = decltype(words)::value;
    const auto s = Matrix_Access::read<W>(sorted ? *sorted : S);
    const auto factor = Matrix_Access::write<W>(L);
    // For at most ten rows the conversions alone cost more than substitution.
    if(s.height > 10)
      {
        auto result
          = kernels::factor_and_invert_accurately<W>(s, factor, first_words);
        if(result)
          {
            inverse = std::make_unique<kernels::Accurate_Inverse>(
              std::move(*result));
            return;
          }
      }
    // Without an inverse, S can still be positive definite.
    for(size_t j = 0; j < s.width; ++j)
      {
        std::fill_n(factor.column(j), j, Fixed_Float<W>());
        std::copy_n(s.column(j) + j, s.height - j, factor.column(j) + j);
      }
    if(!kernels::cholesky<W>(factor))
      throw Not_Positive_Definite(BuildString(
        "Schur complement is not positive definite at ", W, " words"));
  });
}

std::optional<int> Schur_Cholesky_Factor::num_inverse_words() const
{
  return inverse ? std::optional(inverse->words) : std::nullopt;
}

void Schur_Cholesky_Factor::drop_inverse()
{
  inverse.reset();
}

void Schur_Cholesky_Factor::lower_triangular_solve(Matrix &b) const
{
  SDPB_ASSERT_EQUAL(b.Height(), L.Height());
  if(row_order)
    b = permuted(b, *row_order, Permutation::rows);
  Sdpb::lower_triangular_solve(L, b);
}

void Schur_Cholesky_Factor::lower_triangular_transpose_solve(Matrix &b) const
{
  SDPB_ASSERT_EQUAL(b.Height(), L.Height());
  SDPB_ASSERT_EQUAL(b.Width(), 1);
  with_words(b.num_words(), [&](auto words) {
    constexpr int W = decltype(words)::value;
    kernels::solve_lower_transposed<W>(Matrix_Access::read<W>(L),
                                       Matrix_Access::write<W>(b));
  });
  if(row_order)
    b = permuted(b, *row_order, Permutation::undo_rows);
}

size_t estimate_bytes_to_factor(const Matrix &S)
{
  return cholesky_memory_ratio * get_heap_allocated_bytes(S);
}
size_t estimate_bytes_to_solve(const size_t height, const size_t element_bytes)
{
  return 4 * element_bytes * height * columns_per_task;
}
size_t get_heap_allocated_bytes(const Schur_Cholesky_Factor &factor)
{
  size_t bytes = get_heap_allocated_bytes(factor.L);
  if(factor.row_order)
    bytes += factor.row_order->capacity() * sizeof(int64_t);
  if(factor.inverse)
    bytes += sizeof(*factor.inverse)
             + kernels::allocated_bytes(factor.inverse->residues)
             + factor.inverse->row_exponents.capacity() * sizeof(int32_t);
  return bytes;
}

Staircase_Matrix
Schur_Cholesky_Factor::lower_triangular_solve(const Staircase_Matrix &B) const
{
  SDPB_ASSERT_EQUAL(L.Height(), B.height);
  SDPB_ASSERT(row_order == B.order,
              "The Schur factor and B have different row orders");
  Staircase_Matrix P = B.with_same_stairs();
  // Keep only a panel of dense columns per task. Group columns of
  // similar lengths and scatter directly into disjoint columns of P.
  with_words(B.entries.num_words(), [&](auto words) {
    constexpr int W = decltype(words)::value;
    const auto *from = Matrix_Access::read<W>(B.entries).data;
    auto *to = Matrix_Access::write<W>(P.entries).data;
    kernels::parallel_for_chunks(
      B.columns.size(), columns_per_task,
      [&](const size_t first, const size_t count) {
        kernels::Array<Fixed_Float<W>> panel(B.height, count);
        const auto column
          = [&](size_t k) { return B.by_first_row.at(first + k); };
        for(size_t k = 0; k < count; ++k)
          {
            const size_t c = column(k), first_row = B.first_row.at(c);
            std::fill_n(panel.column(k), first_row, Fixed_Float<W>());
            for(size_t i = first_row; i < size_t(B.height); ++i)
              {
                const auto &entry = from[B.start.at(c) + i];
                panel(i, k) = inverse
                                ? ldexp(entry, -inverse->row_exponents.at(i))
                                : entry;
              }
          }
        if(inverse)
          {
            // The panels already run in parallel. Larger tiles reuse more of
            // each factor. At 16 words a 96 by 72 tile with the longest
            // inverse and packed factors can exceed 4 MiB of scratch.
            constexpr kernels::Tile_Size solve_tile_size{96,
                                                         W < 16 ? 72u : 36u};
            const auto &left = inverse->residues;
            const kernels::Residue_Matrix right(
              Residues_Of::columns, left.basis().num_digits,
              kernels::Array_View<const Fixed_Float<W>>(panel.view()));
            kernels::residue_product<W>(
              left, right,
              [&](size_t i, size_t k, const Fixed_Float<W> &sum) {
                const size_t c = column(k);
                if(i >= size_t(B.first_row.at(c)))
                  to[P.start.at(c) + i] = sum;
              },
              kernels::Entries::all, solve_tile_size);
          }
        else
          {
            kernels::solve_lower<W>(Matrix_Access::read<W>(L), panel.view());
            for(size_t k = 0; k < count; ++k)
              {
                const size_t c = column(k);
                for(size_t i = B.first_row.at(c); i < size_t(B.height); ++i)
                  to[P.start.at(c) + i] = panel(i, k);
              }
          }
      });
  });
  return P;
}
}
