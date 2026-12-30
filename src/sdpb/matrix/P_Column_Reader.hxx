#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/Q_Cholesky.hxx"
#include "sdpb/matrix/kernels/Matrix_Access.hxx"
#include "sdpb/matrix/kernels/q/P_Block.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

namespace Sdpb
{
// The local blocks of P for Q_Cholesky::syrk_by_columns(), one or two ranges
// of columns at a time. It holds the ranges of one block, and whole blocks if
// there is memory for them. The entries of a result are valid until the next
// call.
template <int L> class P_Column_Reader
{
public:
  // width: the number of columns of a range, at most N. The last range can have
  // fewer.
  P_Column_Reader(const std::vector<int64_t> &heights, const int N,
                  const int width, const size_t kept_bytes,
                  const Q_Cholesky::Fill_Columns &fill)
      : heights(heights),
        N(N),
        width(width),
        fill(fill),
        // Only if a range has all columns
        is_kept(width == N ? choose_kept_blocks(kept_bytes)
                           : std::vector<bool>(heights.size(), false)),
        kept(heights.size())
  {}

  // The columns of block b from first on
  kernels::P_Block<L> left_range(const size_t b, const int first)
  {
    const auto height = heights.at(b);
    const int left = std::min(width, N - first);
    if(is_kept.at(b))
      {
        if(kept.at(b).Height() == 0)
          {
            Matrix P(height, N);
            fill(b, 0, P);
            kept.at(b) = std::move(P);
          }
        return nonzero_columns(kept.at(b), {{first, left}});
      }
    // Drop the old allocation before changing block dimensions.
    const int capacity = left + std::min(width, N - first - left);
    if(storage.Height() != height || storage.Width() != capacity)
      {
        storage = Matrix();
        storage = Matrix(height, capacity);
      }
    fill(b, first, View(storage, 0, 0, height, left));
    stored_block = b;
    stored_first = first;
    return nonzero_columns(storage, {{first, left}});
  }

  // The same, and the columns from second on. The last left_range() has to be
  // the one of b and first: it is still in memory, for all its cross products.
  kernels::P_Block<L>
  with_right_range(const size_t b, const int first, const int second)
  {
    SDPB_ASSERT(!is_kept.at(b) && stored_block == b && stored_first == first,
                "The left range isn't there", SDPB_DEBUG_STRING(b),
                SDPB_DEBUG_STRING(first));
    const int left = std::min(width, N - first),
              right = std::min(width, N - second);
    fill(b, second, View(storage, 0, left, heights.at(b), right));
    return nonzero_columns(storage, {{first, left}, {second, right}});
  }

private:
  struct Range
  {
    int first, width;
  };

  // The largest blocks that fit together into the given number of bytes,
  // except for block 0: syrk_by_columns() reads it first in the product and
  // last before that, so it is in storage.
  [[nodiscard]] std::vector<bool>
  choose_kept_blocks(const size_t kept_bytes) const
  {
    std::vector<size_t> order(heights.size());
    std::iota(order.begin(), order.end(), size_t(0));
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      return heights.at(a) > heights.at(b);
    });
    std::vector<bool> result(heights.size(), false);
    size_t left = kept_bytes;
    for(const size_t b : order)
      {
        const size_t bytes
          = size_t(heights.at(b)) * N * sizeof(kernels::Fixed_Float<L>);
        if(b == 0 || bytes > left)
          continue;
        result.at(b) = true;
        left -= bytes;
      }
    return result;
  }

  // P has the columns of the ranges, one after the other. Omit zero columns,
  // including constraints absent on this block.
  static kernels::P_Block<L>
  nonzero_columns(const Matrix &P, const std::vector<Range> &ranges)
  {
    const auto values = kernels::Matrix_Access::read<L>(P);
    const auto height = P.Height();
    kernels::P_Block<L> block;
    block.height = height;
    block.entries = values.data;
    size_t start = 0;
    for(const auto &range : ranges)
      {
        std::vector<int> top(range.width);
        kernels::parallel_for(top.size(), [&](const size_t j) {
          int row = 0;
          while(row < height && values(row, start + j).is_zero())
            ++row;
          top[j] = row;
        });
        for(int j = 0; j < range.width; ++j)
          if(top[j] < height)
            {
              block.columns.push_back(range.first + j);
              block.first_row.push_back(top[j]);
              block.start.push_back((start + j) * height);
            }
        start += range.width;
      }
    return block;
  }

  const std::vector<int64_t> &heights;
  int N, width;
  const Q_Cholesky::Fill_Columns &fill;
  std::vector<bool> is_kept;
  std::vector<Matrix> kept;
  // The left range, then the right one
  Matrix storage;
  size_t stored_block = 0;
  int stored_first = -1;
};
}
