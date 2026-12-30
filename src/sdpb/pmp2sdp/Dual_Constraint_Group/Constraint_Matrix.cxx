#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "Constraint_Matrix.hxx"

#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
Constraint_Matrix::Constraint_Matrix(
  const size_t num_points, const size_t num_pairs, const size_t width,
  const std::function<bool(size_t pair, size_t column)> &is_stored)
    : num_points(num_points),
      num_pairs(num_pairs),
      width(width),
      offsets(width * num_pairs, not_stored)
{
  size_t num_values = 0;
  for(size_t column = 0; column < width; ++column)
    for(size_t pair = 0; pair < num_pairs; ++pair)
      if(is_stored(pair, column))
        {
          offsets.at(column * num_pairs + pair) = num_values;
          num_values += num_points;
        }
  _values.resize(num_values);
}

Constraint_Matrix::Constraint_Matrix(const Simple_Matrix<BigFloat> &B)
    : Constraint_Matrix(B.Height(), 1, B.Width(),
                        [](size_t, size_t) { return true; })
{
  for(size_t column = 0; column < width; ++column)
    for(size_t row = 0; row < num_points; ++row)
      segment(0, column)[row] = B(row, column);
}

const BigFloat *
Constraint_Matrix::segment(const size_t pair, const size_t column) const
{
  const size_t offset = offsets.at(column * num_pairs + pair);
  return offset == not_stored ? nullptr : _values.data() + offset;
}

BigFloat *Constraint_Matrix::segment(const size_t pair, const size_t column)
{
  return const_cast<BigFloat *>(
    static_cast<const Constraint_Matrix &>(*this).segment(pair, column));
}

const BigFloat &
Constraint_Matrix::operator()(const size_t row, const size_t column) const
{
  static const BigFloat zero(0);
  SDPB_ASSERT(row < Height(), SDPB_DEBUG_STRING(row));
  const auto *samples = segment(row / num_points, column);
  return samples == nullptr ? zero : samples[row % num_points];
}
}
