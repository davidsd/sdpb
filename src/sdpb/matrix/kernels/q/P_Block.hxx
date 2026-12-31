// The rows that one block of the SDP contributes to Q = P^T P: P_j = L_j^{-1}
// B_j.
#pragma once

#include "sdpb/matrix/kernels/Array.hxx"
#include "sdpb/matrix/kernels/Fixed_Float.hxx"

#include <vector>

namespace Sdpb::kernels
{
// A view: it doesn't own the entries.
template <int L> struct P_Block
{
  size_t height = 0; // number of rows
  // The index 0 .. N - 1 of each stored column, increasing. The other columns
  // are zero
  std::vector<int> columns;
  // The first nonzero row of each stored column, or height. What is above
  // isn't stored
  std::vector<int> first_row;
  // The entries of the stored columns, one column after the other
  const kernels::Fixed_Float<L> *entries = nullptr;
  // Column c is column(c)[first_row[c]] .. column(c)[height - 1]
  std::vector<size_t> start;
  [[nodiscard]] const kernels::Fixed_Float<L> *column(const size_t c) const
  {
    return entries + start[c];
  }

  // Makes the array of entries, not yet written, for the height, columns and
  // first rows that are set. An unused column in front keeps column(c) inside
  // the array
  Array<kernels::Fixed_Float<L>> make_entries()
  {
    size_t end = height;
    start.clear();
    for(const int first : first_row)
      {
        start.push_back(end - first);
        end += height - first;
      }
    Array<kernels::Fixed_Float<L>> result(end, 1);
    entries = result.data();
    return result;
  }
};
}
