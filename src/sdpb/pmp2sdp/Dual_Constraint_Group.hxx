#pragma once

// Dual_Constraint_Group represents a set of constraints of the form
//
//   Tr(A_p Y) + (B y)_p = c_p
//
// for a fixed j in the definition of SDP above. Here p corresponds to
//
//   p <-> (r,s,k) where 0 <= s < dim,
//                       0 <= r <= s,
//                       0 <= k <= degree
//
//   0 <= p < (degree+1)*dim*(dim+1)/2 = P'
//
// The constraints of a full SDP can be thought of as a collection of
// Dual_Constraint_Groups labeled by 0<=j<J.
//
// Dual_Constraint_Group's are currently only used as an intermediate
// data structure between the polynomial matrices defining an PMP and a
// full SDP.  By directly combining Dual_Constraint_Groups into an SDP
// using sdpFromDual_Constraint_Groups, it is possible to define slightly
// more general optimization problems than those produced by
// bootstrapSDP.  Perhaps this level of generality will be useful in
// the future.
//

#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "Dual_Constraint_Group/Constraint_Matrix.hxx"
#include "sdpb/pmp/Polynomial_Vector_Matrix.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <array>
#include <optional>
#include <vector>

namespace Sdpb
{
// The size of a block's numbers at its sample points, before it is written at
// other points (--encodingPoints), as binary logarithms. See
// compute_initial_scale_log2.hxx.
struct Block_Scale
{
  // For each column of [c | B], its largest |entry|; none for a zero column
  std::vector<std::optional<double>> columns;
  // The median over the sample points of the squared norm of the even
  // bilinear basis: the size of the matrices A_p
  double basis = 0;
};

class Dual_Constraint_Group
{
public:
  size_t block_index{};
  size_t dim{};
  size_t num_points{};

  // constraint_matrix = B, a P'xN Matrix
  Constraint_Matrix constraint_matrix;

  // constraint_constants = c, a vector of length P'
  std::vector<BigFloat> constraint_constants;

  // bilinear_bases is a vector of Matrices encoding the v_{b,k}
  // entering the constraint matrices A_p, as described
  // above. `bilinear_bases' here has the structure of
  // `bilinear_bases[j]' above for some fixed j.
  std::array<Simple_Matrix<BigFloat>, 2> bilinear_bases;

  // The next two are not written to the SDP.

  // The block's scale at its sample points, if it is part of an SDP written
  // at encoding points; also for a block of a single sample point, which
  // stays there
  std::optional<Block_Scale> scale_at_sample_points;
  // Decimal digits lost in the step from the sample points to the encoding
  // points (an estimate)
  double encoding_digits_lost = 0;

  Dual_Constraint_Group() = default;
  // normalization: the program's, for which m's polynomial vectors are solved
  // (see Normalized_Polynomials); nullptr for (1, 0, ..., 0).
  // sampling_comm: the ranks that sample the polynomials together, this rank
  // having m (see sample_constraints.hxx).
  // The group does not depend on sampling_comm nor on num_threads.
  Dual_Constraint_Group(size_t block_index, const Polynomial_Vector_Matrix &m,
                        const std::vector<BigFloat> *normalization = nullptr,
                        const mpi::Comm &sampling_comm = mpi::COMM_SELF,
                        size_t num_threads = 1);
};
}
