//=======================================================================
// Copyright 2014-2015 David Simmons-Duffin.
// Distributed under the MIT License.
// (See accompanying file LICENSE or copy at
//  http://opensource.org/licenses/MIT)
//=======================================================================

#include "../Dual_Constraint_Group.hxx"
#include "sdpb_util/assert.hxx"

void write_block_json(std::ostream &output_stream,
                      const Dual_Constraint_Group &group);

std::array<El::Matrix<El::BigFloat>, 2>
sample_bilinear_basis(const std::array<Polynomial_Vector, 2> &bilinear_basis,
                      const std::vector<El::BigFloat> &sample_points,
                      const std::vector<El::BigFloat> &sample_scalings);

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
  const size_t &Block_index, const Polynomial_Vector_Matrix &m,
  const size_t num_nodes_at_infinity)
    : block_index(Block_index),
      dim(m.polynomials.Height()),
      num_points(m.sample_points.size())
{
  const auto &polys = m.polynomials;
  ASSERT_EQUAL(polys.Height(), polys.Width());

  const size_t numConstraints(num_points * dim * (dim + 1) / 2),
    vectorDim(polys(0, 0).size());

  // Form the constraint_matrix B and constraint_constants c from the
  // polynomials (1,y) . \vec P^{rs}(x)

  // The first element of each vector \vec P^{rs}(x) multiplies the constant 1
  constraint_constants.resize(numConstraints);
  // The rest multiply decision variables y
  constraint_matrix.Resize(numConstraints, vectorDim - 1);

  // Populate B and c by sampling the polynomial matrix
  int p = 0;
  for(size_t c = 0; c < dim; c++)
    {
      for(size_t r = 0; r <= c; r++)
        {
          for(size_t k = 0; k < num_points; k++)
            {
              const El::BigFloat &x = m.sample_points.at(k);
              const El::BigFloat &scale = m.sample_scalings.at(k);
              constraint_constants[p] = scale * polys(r, c)[0](x);
              for(size_t n = 1; n < vectorDim; ++n)
                {
                  constraint_matrix.Set(p, n - 1, -scale * polys(r, c)[n](x));
                }
              ++p;
            }
        }
    }

  apply_nodes_at_infinity(*this, m, num_nodes_at_infinity);

  if(!m.encoding_points.empty())
    {
      // pmp2sdp --encodingPoints: B and c above are the block at its
      // approximation points; write it at the encoding points.
      // The block's scale in the default encoding (its rows above,
      // and the bilinear bases it would have), for SDPB's start scale
      default_column_log2 = column_log2_max_abs(*this);
      default_basis_log2 = basis_log2_scale(sample_bilinear_basis(
        m.bilinear_basis, m.sample_points, m.reduced_sample_scalings)[0]);
      encoding_digits_lost = reencode_dual_constraint_group(
        *this, m.sample_points, m.reduced_sample_scalings, m.encoding_points,
        m.encoding_scalings,
        {m.bilinear_basis[0].size(), m.bilinear_basis[1].size()});
      return;
    }

  // The matrix Y has two blocks Y_1, Y_2.  The bilinear_bases for the
  // constraint matrices A_p are given by sampling the following
  // vectors for each block:
  //
  //   Y_1: {q_0(x), ..., q_delta1(x)}
  //   Y_2: {\sqrt(x) q_0(x), ..., \sqrt(x) q_delta2(x)

  bilinear_bases = sample_bilinear_basis(m.bilinear_basis, m.sample_points,
                                         m.reduced_sample_scalings);
  // A block of degree 0 is not re-encoded under the two-set encoding
  // (only rescaled by scale_degree_0_blocks): this is its default scale
  if(num_points < 2)
    {
      default_column_log2 = column_log2_max_abs(*this);
      default_basis_log2 = basis_log2_scale(bilinear_bases[0]);
    }
}
