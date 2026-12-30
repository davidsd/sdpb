#pragma once

#include "sdpb/matrix/Staircase_Matrix.hxx"

#include <cstdint>

namespace Sdpb
{
// The rows (c, B) of a block of an SDP
struct Block_Rows
{
  Matrix c;
  Staircase_Matrix B;
};

struct Combined_Rows
{
  Block_Rows rows;
  int64_t scale_log2 = 0;
};

// Row p of the result is 2^scale_log2 sum_q coefficients(p, q) (row q).
// The power of 2 makes the largest row about as long as the largest of the
// given ones, measured by the sum of its |entries|. The solver's start and its
// first steps depend on the size of the rows, and the caller's coefficients can
// have any.
Combined_Rows combine_rows(const Block_Rows &rows, const Matrix &coefficients);

// c - B y, one number for each row
Matrix c_minus_By(const Matrix &c, const Staircase_Matrix &B, const Matrix &y);
}
