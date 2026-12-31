#include "sdpb/matrix/Staircase_Matrix.hxx"

#include "sdpb/matrix/kernels/Matrix_Access.hxx"
#include "sdpb/matrix/kernels/dense_dot.hxx"
#include "sdpb/matrix/kernels/q/P_Block.hxx"
#include "sdpb/matrix/with_words.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <map>
#include <numeric>

namespace Sdpb
{
using kernels::Fixed_Float;
using kernels::Matrix_Access;

namespace
{
// columns_of_row[i]: the columns where row i isn't zero, increasing
std::vector<int64_t>
order_rows_by_zeros(const std::vector<std::vector<int>> &columns_of_row,
                    const int64_t width)
{
  std::map<std::vector<int>, std::vector<int64_t>> rows_with_columns;
  for(size_t row = 0; row < columns_of_row.size(); ++row)
    rows_with_columns[columns_of_row[row]].push_back(int64_t(row));
  // Next comes the set of rows that adds the fewest columns to those already
  // present, of several the largest
  std::vector<int64_t> order;
  std::vector<bool> present(width);
  while(!rows_with_columns.empty())
    {
      const auto cost = [&](const auto &set) {
        const auto added
          = std::count_if(set.first.begin(), set.first.end(),
                          [&](const int c) { return !present[c]; });
        return std::make_pair(int64_t(added), -int64_t(set.second.size()));
      };
      const auto best = std::min_element(
        rows_with_columns.begin(), rows_with_columns.end(),
        [&](const auto &a, const auto &b) { return cost(a) < cost(b); });
      for(const int column : best->first)
        present[column] = true;
      order.insert(order.end(), best->second.begin(), best->second.end());
      rows_with_columns.erase(best);
    }
  return order;
}
}

void Staircase_Matrix::allocate()
{
  // A full column of padding puts the virtual origin of every
  // column inside the array, including the first one.
  size_t end = height;
  start.clear();
  for(const int first : first_row)
    {
      start.push_back(end - first);
      end += height - first;
    }
  SDPB_ASSERT(end <= INT_MAX,
              "Compressed block exceeds the matrix height limit",
              SDPB_DEBUG_STRING(end));
  entries = Matrix(int64_t(end), 1);
  // A copy of the block copies the padding too.
  Zero(View(entries, 0, 0, height, 1));
  by_first_row.resize(columns.size());
  std::iota(by_first_row.begin(), by_first_row.end(), size_t(0));
  std::stable_sort(by_first_row.begin(), by_first_row.end(),
                   [&](const size_t a, const size_t b) {
                     return first_row[a] < first_row[b];
                   });
}
Staircase_Matrix &Staircase_Matrix::operator*=(const BigFloat &c)
{
  entries *= c;
  return *this;
}
size_t Staircase_Matrix::AllocatedMemory() const
{
  return entries.AllocatedMemory();
}
size_t get_heap_allocated_bytes(const Staircase_Matrix &A)
{
  return get_heap_allocated_bytes(A.entries)
         + sizeof(int64_t) * A.order.capacity()
         + sizeof(int) * (A.columns.capacity() + A.first_row.capacity())
         + sizeof(size_t) * (A.start.capacity() + A.by_first_row.capacity());
}
template <int L> kernels::P_Block<L> Staircase_Matrix::view() const
{
  return {size_t(height), columns, first_row,
          Matrix_Access::read<L>(entries).data, start};
}
#define SDPB_BLOCK(L)                                                         \
  template kernels::P_Block<L> Staircase_Matrix::view<L>() const;
SDPB_FOR_EACH_WORDS(SDPB_BLOCK)
#undef SDPB_BLOCK

Staircase_Matrix::Staircase_Matrix(const Matrix &A)
    : height(A.Height()), width(A.Width())
{
  with_words(A.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto a = Matrix_Access::read<L>(A);
    std::vector<std::vector<int>> columns_of_row(height);
    // Each task writes its own rows, reading runs of adjacent entries.
    constexpr size_t rows_per_task = 64;
    kernels::parallel_for_chunks(
      a.height, rows_per_task, [&](const size_t first, const size_t count) {
        for(size_t j = 0; j < a.width; ++j)
          for(size_t i = first; i < first + count; ++i)
            if(!a(i, j).is_zero())
              columns_of_row.at(i).push_back(int(j));
      });
    order = order_rows_by_zeros(columns_of_row, width);
    for(size_t j = 0; j < a.width; ++j)
      {
        size_t first = 0;
        while(first < a.height && a(order[first], j).is_zero())
          ++first;
        if(first == a.height)
          continue;
        columns.push_back(int(j));
        first_row.push_back(int(first));
      }
    allocate();
    auto *const data = Matrix_Access::write<L>(entries).data;
    // Disjoint stored columns.
    kernels::parallel_pieces(columns.size(), [&](size_t c) {
      for(size_t i = first_row.at(c); i < a.height; ++i)
        data[start.at(c) + i] = a(order.at(i), columns.at(c));
    });
  });
}

Staircase_Matrix Staircase_Matrix::with_same_stairs() const
{
  Staircase_Matrix result;
  result.height = height;
  result.width = width;

  result.columns = columns;
  result.first_row = first_row;
  result.allocate();
  return result;
}

void Staircase_Matrix::add_absolute_product(const Orientation orientation,
                                            const Matrix &x, Matrix &y) const
{
  const bool transposed = orientation != Orientation::NORMAL;
  SDPB_ASSERT(&x != &y, "The output must be distinct from the input");
  SDPB_ASSERT_EQUAL(x.Width(), 1);
  SDPB_ASSERT_EQUAL(y.Width(), 1);
  SDPB_ASSERT_EQUAL(x.Height(), transposed ? height : width);
  SDPB_ASSERT_EQUAL(y.Height(), transposed ? width : height);
  with_words(entries.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const auto *data = Matrix_Access::read<L>(entries).data;
    const auto input = Matrix_Access::read<L>(x);
    const auto output = Matrix_Access::write<L>(y);
    for(size_t j = 0; j < columns.size(); ++j)
      for(int64_t i = first_row[j]; i < height; ++i)
        {
          const auto row = order.empty() ? i : order[i];
          auto &value = output(transposed ? columns[j] : row, 0);
          value = value
                  + kernels::fabs(data[start[j] + i])
                      * kernels::fabs(input(transposed ? row : columns[j], 0));
        }
  });
}

void Gemv(const Orientation orientation, const BigFloat &alpha_input,
          const Staircase_Matrix &A, const Matrix &x,
          const BigFloat &beta_input, Matrix &y)
{
  SDPB_ASSERT(&x != &y, "Gemv output must not overwrite its input");
  SDPB_ASSERT_EQUAL(x.Width(), y.Width());
  const bool transposed = orientation != Orientation::NORMAL;
  SDPB_ASSERT_EQUAL(x.Height(), transposed ? A.height : A.width);
  SDPB_ASSERT_EQUAL(y.Height(), transposed ? A.width : A.height);
  // beta is a supplied coefficient. Zero means never read y.
  if(beta_input == BigFloat(0))
    Zero(y);
  else
    y *= beta_input;
  with_words(A.entries.num_words(), [&](auto words) {
    constexpr int L = decltype(words)::value;
    const Fixed_Float<L> minus_alpha = -kernels::from_BigFloat<L>(alpha_input);
    const auto *const entries = Matrix_Access::read<L>(A.entries).data;
    const auto y_view = Matrix_Access::write<L>(y);
    const auto x_view = Matrix_Access::read<L>(x);
    const auto row = [&](const int64_t place) {
      return A.order.empty() ? place : A.order[place];
    };
    if(transposed)
      {
        kernels::Array<Fixed_Float<L>> scaled_x(A.height, x.Width());
        for(int64_t j = 0; j < x.Width(); ++j)
          for(int64_t i = 0; i < A.height; ++i)
            scaled_x(i, j) = minus_alpha * x_view(row(i), j);
        // Up to 32 columns with the same first row at a time
        std::vector<std::pair<size_t, size_t>> pieces;
        for(size_t k = 0; k < A.columns.size();)
          {
            size_t end = k + 1;
            while(end < A.columns.size() && end < k + 32
                  && A.first_row[A.by_first_row[end]]
                       == A.first_row[A.by_first_row[k]])
              ++end;
            pieces.emplace_back(k, end);
            k = end;
          }
        kernels::parallel_pieces(pieces.size(), [&](const size_t piece) {
          const auto [begin, end] = pieces[piece];
          const int first = A.first_row[A.by_first_row[begin]];
          const auto column
            = [&](const int i) { return A.by_first_row[begin + i]; };
          kernels::subtract_product<L>(
            int(A.height) - first, int(end - begin), int(x.Width()),
            [&](const int i) { return entries + A.start[column(i)] + first; },
            [&](const int j) { return scaled_x.column(j) + first; },
            [&](const int i, const int j) {
              return y_view(A.columns[column(i)], j);
            },
            [&](const int i, const int j, const Fixed_Float<L> &value) {
              y_view(A.columns[column(i)], j) = value;
            });
        });
        return;
      }
    // In the order by_first_row
    kernels::Array<Fixed_Float<L>> scaled_x(A.columns.size(), x.Width());
    for(int64_t j = 0; j < x.Width(); ++j)
      for(size_t k = 0; k < A.columns.size(); ++k)
        scaled_x(k, j) = minus_alpha * x_view(A.columns[A.by_first_row[k]], j);
    // Pack one panel at a time for cache locality. Every row has one
    // owner, which adds panels in order regardless of the thread count.
    constexpr size_t rows_per_task = 64, columns_per_panel = 64;
    kernels::parallel_for_chunks(
      A.height, rows_per_task, [&](const int64_t first, const int64_t count) {
        size_t num_columns = 0;
        while(num_columns < A.columns.size()
              && A.first_row[A.by_first_row[num_columns]] < first + count)
          ++num_columns;
        if(num_columns == 0)
          return;
        kernels::Array<Fixed_Float<L>> rows(
          std::min(columns_per_panel, num_columns), count);
        for(size_t begin = 0; begin < num_columns; begin += columns_per_panel)
          {
            const size_t width
              = std::min(columns_per_panel, num_columns - begin);
            for(size_t k = 0; k < width; ++k)
              {
                const size_t c = A.by_first_row[begin + k];
                for(int64_t i = 0; i < count; ++i)
                  rows(k, i) = first + i < A.first_row[c]
                                 ? Fixed_Float<L>()
                                 : entries[A.start[c] + first + i];
              }
            kernels::subtract_product<L>(
              int(width), int(count), int(x.Width()),
              [&](const int i) { return rows.column(i); },
              [&](const int j) { return scaled_x.column(j) + begin; },
              [&](const int i, const int j) {
                return y_view(row(first + i), j);
              },
              [&](const int i, const int j, const Fixed_Float<L> &value) {
                y_view(row(first + i), j) = value;
              });
          }
      });
  });
}
}
