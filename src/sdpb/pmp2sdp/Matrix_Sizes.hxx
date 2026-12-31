#pragma once

#include "Dual_Constraint_Group.hxx"

#include <cstddef>

namespace Sdpb
{
// The numbers of elements of the solver's matrices for the blocks of this
// rank
class Matrix_Sizes
{
public:
  void add(const Dual_Constraint_Group &group);
  // Checks that the matrix B of each block has N columns, N the length of the
  // dual objective b
  void check_width(size_t N) const;
  // Prints the sizes for all ranks, and estimates of the RAM they take.
  // Collective.
  void print(size_t N) const;

private:
  size_t P = 0;
  size_t constraint_matrix = 0;
  size_t bilinear_bases = 0;
  size_t bilinear_pairing_blocks = 0;
  size_t psd_blocks = 0;
  size_t schur_blocks = 0;
};
}
