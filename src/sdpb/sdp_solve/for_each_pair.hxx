#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/parallel_for.hxx"

#include <cstddef>
#include <utility>
#include <vector>

namespace Sdpb
{
// The constraints of one block j are labeled by pairs 0 <= r <= s < m_j and
// sample points 0 <= k <= d_j, see SDP.hxx. x, c and the Schur complement
// have the d_j+1 sample points of a pair together, pair after pair.

// Position of the pair (r,s) = (row_block, column_block), where
// row_block <= column_block
inline size_t pair_index(const size_t row_block, const size_t column_block)
{
  return column_block * (column_block + 1) / 2 + row_block;
}

// Calls body(row_block, column_block) for all pairs, in parallel
template <class Body> void for_each_pair(const size_t dim, const Body &body)
{
  std::vector<std::pair<size_t, size_t>> pairs;
  for(size_t column_block = 0; column_block < dim; ++column_block)
    for(size_t row_block = 0; row_block <= column_block; ++row_block)
      pairs.emplace_back(row_block, column_block);
  parallel_for(pairs.size(), [&](const size_t index) {
    const auto &[row_block, column_block] = pairs[index];
    body(row_block, column_block);
  });
}

// Submatrix (row_block, column_block) of a matrix that consists of square
// submatrices with the given size
inline Const_Matrix_View
get_submatrix(const Matrix &A, const size_t row_block,
              const size_t column_block, const size_t size)
{
  return LockedView(A, row_block * size, column_block * size, size, size);
}
inline Matrix_View get_submatrix(Matrix &A, const size_t row_block,
                                 const size_t column_block, const size_t size)
{
  return View(A, row_block * size, column_block * size, size, size);
}

// The elements of a vector for one pair, block_size = d_j+1 of them
inline Const_Matrix_View
get_subvector(const Matrix &v, const size_t row_block,
              const size_t column_block, const size_t block_size)
{
  return LockedView(v, pair_index(row_block, column_block) * block_size, 0,
                    block_size, 1);
}
inline Matrix_View
get_subvector(Matrix &v, const size_t row_block, const size_t column_block,
              const size_t block_size)
{
  return View(v, pair_index(row_block, column_block) * block_size, 0,
              block_size, 1);
}
}
