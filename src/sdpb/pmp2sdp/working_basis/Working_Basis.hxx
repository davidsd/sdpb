#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstddef>
#include <filesystem>
#include <utility>
#include <vector>

namespace Sdpb
{
// Another basis T of the functional, alpha = T alpha'. A polynomial matrix
// program written for alpha' has the polynomial vectors p' = T^T p, the
// normalization n' = T^T n and the objective a' = T^T a. It is the same
// program: alpha' is a solution if and only if T alpha' is one of the
// original.
//
// The components of alpha' are the working basis: the one in which the SDP is
// written and SDPB solves it. pmp2sdp makes it for the program
// (Working_Basis_Maker.hxx) or takes that of another SDP. The components of
// alpha, in which the program was given, are the original basis.
struct Working_Basis
{
  // Column j: the pairs (i, T_ij) of its nonzero entries
  using Column = std::vector<std::pair<size_t, BigFloat>>;
  std::vector<Column> columns;
  // How many decimal digits are expected to cancel in the rows of the SDP
  // when the basis is changed
  double expected_digits_lost = 0;

  [[nodiscard]] size_t num_entries() const;
};

// The file is a text of words separated by white space:
//
//   functional_basis 2
//   <number of columns> <expected_digits_lost>
//   for each column: j <number of entries> i T_ij i T_ij ...
//
// with T_ij = M 2^E written as MpE, M and E integers.
// Numbers are rounded to significant_bits when they are written, and read
// exactly if the current precision holds as many.
void write_working_basis(const std::filesystem::path &path,
                         const Working_Basis &basis, long significant_bits);
Working_Basis read_working_basis(const std::filesystem::path &path);
}
