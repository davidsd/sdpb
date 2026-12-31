#pragma once

#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"

#include <functional>
#include <limits>
#include <vector>

namespace Sdpb
{
// The P' x N matrix B of a block. Its column n holds, for each pair (r,s) of
// the block's matrix, the samples of one polynomial at the num_points sample
// points: a segment of num_points rows. The segments of polynomials that are
// identically zero are not stored. In the programs of several correlators
// these are most of the matrix.
class Constraint_Matrix
{
public:
  Constraint_Matrix() = default;
  // The segments for which is_stored(pair, column) is false are zero.
  Constraint_Matrix(
    size_t num_points, size_t num_pairs, size_t width,
    const std::function<bool(size_t pair, size_t column)> &is_stored);
  // Every segment stored: one of B.Height() rows a column
  explicit Constraint_Matrix(const Simple_Matrix<BigFloat> &B);

  [[nodiscard]] size_t Height() const { return num_points * num_pairs; }
  [[nodiscard]] size_t Width() const { return width; }

  // The num_points samples of a pair and column; nullptr if they are zero
  [[nodiscard]] BigFloat *segment(size_t pair, size_t column);
  [[nodiscard]] const BigFloat *segment(size_t pair, size_t column) const;
  [[nodiscard]] const BigFloat &operator()(size_t row, size_t column) const;

  // The entries that are stored
  [[nodiscard]] std::vector<BigFloat> &values() { return _values; }
  [[nodiscard]] const std::vector<BigFloat> &values() const { return _values; }

private:
  static constexpr size_t not_stored = std::numeric_limits<size_t>::max();
  size_t num_points = 0, num_pairs = 0, width = 0;
  // Where the segment of (pair, column) begins in _values:
  // offsets[column * num_pairs + pair]
  std::vector<size_t> offsets;
  std::vector<BigFloat> _values;
};
}
