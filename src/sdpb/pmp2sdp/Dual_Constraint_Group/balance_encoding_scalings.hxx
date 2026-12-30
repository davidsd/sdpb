#pragma once

#include "../Dual_Constraint_Group.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <optional>
#include <vector>

// The encoding scalings for SDPB's start on a feasibility problem.
//
// SDPB starts at multiples of the identity, whose matrices X belong to the
// measure sum_k w_k delta(x - y_k) of the block's encoding points y_k and
// scalings w_k, times the weights of the interval for a block on [a,b]. Any
// positive scalings give the same constraint. Those that come with the points
// of --encodingPoints poleQuadrature leave the rows of [c | B] many orders of
// magnitude apart. Here each w_k is multiplied by
//
//   G_k^(-a),  G_k the largest |entry| of [c | B] at y_k,
//
// for a in [0,1]. The default a = 1/2 goes halfway, in logarithms, to rows
// of the same size.
//
// The rows of [c | B] are meant as SDPB gets them, solved for the program's
// normalization, also when the group holds the program's own columns
// (normalization (1, 0, ..., 0)), as it does while a working basis is made
// from them: the start then does not depend on the working basis.

namespace Sdpb
{
struct Balanced_Scalings_Report
{
  // The blocks changed, over those of this rank
  size_t num_blocks = 0;
  // The largest log10(max_k G_k / min_k G_k) of a block
  double max_spread_log10 = 0;
};

// Changes the group, the block m written at its encoding points without a
// normalization, and m.encoding_scalings. Does nothing for a block that has
// no encoding points. normalization: the program's; none for (1, 0, ..., 0).
void balance_encoding_scalings(
  Dual_Constraint_Group &group, Polynomial_Vector_Matrix &m,
  const std::optional<std::vector<BigFloat>> &normalization,
  const double exponent, Balanced_Scalings_Report &report);

// Multiply the rows of B and c at the k-th point by factors[k]
void multiply_rows(Dual_Constraint_Group &group,
                   const std::vector<BigFloat> &factors);
}
