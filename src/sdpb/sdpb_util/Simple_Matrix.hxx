#pragma once

#include "assert.hxx"

#include <cstddef>
#include <utility>
#include <vector>

namespace Sdpb
{
// Simple interface for a matrix
template <class T> class Simple_Matrix
{
private:
  size_t height;
  size_t width;
  size_t stride;
  std::vector<T> data;

public:
  // Constructors

  Simple_Matrix(const size_t height, const size_t width)
      : height(height), width(width), stride(height), data(height * width)
  {}

  Simple_Matrix() : Simple_Matrix(0, 0) {}

  // Takes the rows by value: move them in to avoid copying their elements
  explicit Simple_Matrix(std::vector<std::vector<T>> rows)
      : Simple_Matrix(rows.size(), rows.empty() ? 0 : rows[0].size())
  {
    for(size_t i = 0; i < height; i++)
      {
        auto &row = rows[i];
        SDPB_ASSERT_EQUAL(row.size(), width, SDPB_DEBUG_STRING(i),
                          "Input has different row lengths!");
        for(size_t j = 0; j < width; j++)
          {
            (*this)(i, j) = std::move(row[j]);
          }
      }
  }

  // Binary archives store column-major entries and may have padding.
  void Resize(size_t rows, size_t columns, size_t leading_dimension)
  {
    SDPB_ASSERT(
      leading_dimension >= rows
        && (columns == 0 || leading_dimension <= data.max_size() / columns),
      "Invalid matrix dimensions in SDP archive");
    data.resize(leading_dimension * columns);
    height = rows;
    width = columns;
    stride = leading_dimension;
  }
  [[nodiscard]] size_t LDim() const { return stride; }
  T *Buffer() { return data.data(); }
  const T *LockedBuffer() const { return data.data(); }
  // Matrix-like interface

  [[nodiscard]] size_t Height() const { return height; }

  [[nodiscard]] size_t Width() const { return width; }

  T &operator()(const size_t i, const size_t j)
  {
    SDPB_ASSERT(i < height, SDPB_DEBUG_STRING(i), SDPB_DEBUG_STRING(height));
    SDPB_ASSERT(j < width, SDPB_DEBUG_STRING(j), SDPB_DEBUG_STRING(width));
    return data.at(i + j * stride);
  }

  const T &operator()(const size_t i, const size_t j) const
  {
    SDPB_ASSERT(i < height, SDPB_DEBUG_STRING(i), SDPB_DEBUG_STRING(height));
    SDPB_ASSERT(j < width, SDPB_DEBUG_STRING(j), SDPB_DEBUG_STRING(width));
    return data.at(i + j * stride);
  }
};
}
