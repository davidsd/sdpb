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

// The order of the rows of B, also used to pack a symmetric matrix.
template <class Body> void for_each_pair(const size_t dim, const Body &body)
{
  for(size_t s = 0; s < dim; ++s)
    for(size_t r = 0; r <= s; ++r)
      body(r, s);
}

inline std::vector<std::pair<size_t, size_t>> matrix_pairs(const size_t dim)
{
  std::vector<std::pair<size_t, size_t>> pairs;
  pairs.reserve(dim * (dim + 1) / 2);
  for_each_pair(dim, [&](size_t r, size_t s) { pairs.emplace_back(r, s); });
  return pairs;
}

// Same pairs, in any order. Each task writes only its own entries.
template <class Body>
void parallel_for_each_pair(const size_t dim, const Body &body)
{
  const auto pairs = matrix_pairs(dim);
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
