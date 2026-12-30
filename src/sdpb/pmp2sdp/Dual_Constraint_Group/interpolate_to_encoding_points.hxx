#pragma once

#include "../Dual_Constraint_Group.hxx"

#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"

#include <vector>

namespace Sdpb
{
// The second step of --encodingPoints. Changes the group, and returns the
// decimal digits lost to cancellation. The group is block m written at its
// sample points x_k with the scalings s_k = m.reduced_sample_scalings: the
// rows of B and c are s_k R(x_k), R the block's polynomials (divided by the
// poles that the reduced prefactor leaves out). It is changed to the encoding
// points y_j with the scalings w_j: row j becomes
//
//   w_j sum_k l_k(y_j) R(x_k),   l_k the Lagrange polynomials of the x_k,
//
// i.e. w_j times the polynomial through the values R(x_k), at y_j. The
// bilinear bases are orthonormal for the new points and scalings
// (sample_orthonormal_basis). The constraint is the same in other
// coordinates; the objective and the normalization do not change.
//
// The digits lost are an estimate:
//
//   max_j log10( max_n sum_k |l_k(y_j) R_n(x_k)|
//                / max_n |sum_k l_k(y_j) R_n(x_k)| ).
//
// The result does not depend on num_threads.
double interpolate_to_encoding_points(Dual_Constraint_Group &group,
                                      const Polynomial_Vector_Matrix &m,
                                      size_t num_threads);

// L(j, k) = l_k(y_j), l_k the Lagrange polynomials of the points x
Simple_Matrix<BigFloat> lagrange_matrix(const std::vector<BigFloat> &x,
                                        const std::vector<BigFloat> &y);
}
