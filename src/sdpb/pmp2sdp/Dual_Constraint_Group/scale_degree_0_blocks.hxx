#pragma once

#include "sdpb/sdpb_util/mpi.hxx"
#include "../Dual_Constraint_Group.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// The scale of the blocks of degree 0 in an SDP written at encoding points
// (--encodingPoints).
//
// A block of degree 0 has one sample point, e.g. the block of an isolated
// operator. It stays there: its rows are its values, at the scale that the
// input gives them. The rows of the other blocks are at the scale of their
// encoding scalings, many orders of magnitude smaller. Left at the input's
// scale, a block of degree 0 dominates the matrix Q of SDPB's first iteration,
// and its Cholesky decomposition fails at any precision that the rest needs.
//
// At SDPB's start X = Y = Omega 1, a block adds B^T S^-1 B to Q, S made from
// its bilinear bases. These are orthonormal for the blocks at encoding points,
// so |B| sets the size of their terms. For a block of degree 0 the basis is a
// number b, b^2 its sample scaling, and |B| / b^2 sets it.
//
// So a block of degree 0 is multiplied by 2^e, e the integer closest to
//
//   median over the blocks at encoding points of log2 |B c|
//   - log2(|B c| / b^2),       |B c| the largest |entry| of B and c.
//
// The basis stays as it is, which makes this the same constraint
// (compute_initial_scale_log2.hxx). A power of 2 changes no digits. The median,
// because SDPB starts all blocks at the same X and Y, so that a block far
// above or below all others costs iterations; the scales of the others span
// many orders, and a few extreme ones do not move the median.
//
// In an SDP written in a working basis (--workingBasisPrecision) the terms of
// the other blocks add up to 1 in Q. There each block of degree 0 gets the 2^e
// that brings the largest eigenvalue of its own term closest to 1.

namespace Sdpb
{
// log2 of a number for some of the blocks, by the blocks' global indices
using Block_Log2 = std::vector<std::pair<size_t, double>>;

// What the median rule used: log2 |B c| of the blocks at encoding points, and
// log2(|B c| / b^2) of the blocks of degree 0, before their change of scale.
// Zero blocks are left out. The same on all ranks, ordered by index.
struct Encoding_Scale
{
  Block_Log2 encoded, degree_0;

  // The median of encoded; 0 if there are none
  [[nodiscard]] double median_log2() const;
  // e for a block of degree 0 with this log2(|B c| / b^2);
  // 0 without blocks at encoding points
  [[nodiscard]] int64_t degree_0_exponent(double block_log2) const;
};
// The blocks' numbers from all ranks, each block's from one of them
Encoding_Scale
gather_encoding_scale(const Block_Log2 &encoded, const Block_Log2 &degree_0,
                      const mpi::Comm &comm);

// Add the block's number to encoded or to degree_0, unless it is zero
void add_block_log2(const Dual_Constraint_Group &group, Block_Log2 &encoded,
                    Block_Log2 &degree_0);

// log2 of the largest eigenvalue of a degree-0 block's term in Q;
// -infinity for a zero block
double degree_0_term_log2(const Dual_Constraint_Group &group);

// Multiply the group's rows of B and c by 2^exponent
void scale_rows(Dual_Constraint_Group &group, int64_t exponent);

// Multiply the group's rows of B and c, and the scalings of m, whose block it
// is, by 2^exponent: the rows stay "scaling times polynomial", as spectrum
// reads them.
void scale_degree_0_block(Dual_Constraint_Group &group,
                          Polynomial_Vector_Matrix &m, int64_t exponent);
}
