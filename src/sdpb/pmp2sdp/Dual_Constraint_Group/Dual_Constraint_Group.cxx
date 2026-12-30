//=======================================================================
// Copyright 2014-2015 David Simmons-Duffin.
// Distributed under the MIT License.
// (See accompanying file LICENSE or copy at
//  http://opensource.org/licenses/MIT)
//=======================================================================

#include "../Dual_Constraint_Group.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "balance_encoding_scalings.hxx"
#include "compute_initial_scale_log2.hxx"
#include "sample_bilinear_basis.hxx"
#include "sample_constraints.hxx"
#include "interpolate_to_encoding_points.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
namespace
{
// A block on an interval, written at its sample points, gets its encoding
// scalings. These differ from the sample scalings once they are balanced
// (balance_encoding_scalings.hxx).
void change_to_encoding_scalings(Dual_Constraint_Group &group,
                                 const Polynomial_Vector_Matrix &m)
{
  SDPB_ASSERT(m.encoding_points == m.sample_points,
              "A block on an interval stays at its sample points");
  if(m.encoding_scalings != m.sample_scalings)
    {
      std::vector<BigFloat> factors;
      for(size_t k = 0; k < group.num_points; ++k)
        factors.push_back(m.encoding_scalings.at(k) / m.sample_scalings.at(k));
      multiply_rows(group, factors);
    }
  group.bilinear_bases = sample_basis_at_encoding_points(m);
}
}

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
  const std::vector<BigFloat> *normalization, const mpi::Comm &sampling_comm,
  const size_t num_threads)
    : block_index(block_index),
      dim(m.polynomials.Height()),
      num_points(m.sample_points.size())
{
  SDPB_ASSERT_EQUAL(m.polynomials.Height(), m.polynomials.Width());

  // Form the constraint_matrix B and constraint_constants c from the
  // polynomials (1,y) . \vec P^{rs}(x)
  sample_constraints(m, normalization, sampling_comm, num_threads, *this);

  bilinear_bases = sample_bilinear_basis(m);

  const bool has_encoding_points = !m.encoding_points.empty();
  if(has_encoding_points || num_points < 2)
    scale_at_sample_points = block_scale(*this);
  if(has_encoding_points && m.interval)
    change_to_encoding_scalings(*this, m);
  else if(has_encoding_points)
    encoding_digits_lost
      = interpolate_to_encoding_points(*this, m, num_threads);
}
}
