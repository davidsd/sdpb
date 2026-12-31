//=======================================================================
// Copyright 2014-2015 David Simmons-Duffin.
// Distributed under the MIT License.
// (See accompanying file LICENSE or copy at
//  http://opensource.org/licenses/MIT)
//=======================================================================

#include "../Dual_Constraint_Group.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "sample_bilinear_basis.hxx"
#include "sample_constraints.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
// Construct a Dual_Constraint_Group from a Polynomial_Vector_Matrix by
// sampling the matrix at the appropriate number of points, as
// described in SDP.h:
//
//   (1,y) . M(x) is positive semidefinite
//
// is equivalent to
//
//   Tr(A_p Y) + (B y)_p = c_p
//
// for tuples p = (r,s,k).
//
Dual_Constraint_Group::Dual_Constraint_Group(
  const size_t block_index, const Polynomial_Vector_Matrix &m,
  const std::vector<BigFloat> *normalization, const mpi::Comm &sampling_comm)
    : block_index(block_index),
      dim(m.polynomials.Height()),
      num_points(m.sample_points.size())
{
  SDPB_ASSERT_EQUAL(m.polynomials.Height(), m.polynomials.Width());

  // Form the constraint_matrix B and constraint_constants c from the
  // polynomials (1,y) . \vec P^{rs}(x)
  sample_constraints(m, normalization, sampling_comm, *this);

  bilinear_bases = sample_bilinear_basis(m);
}
}
