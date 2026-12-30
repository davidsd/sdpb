#pragma once

#include "sdpb/sdpb_util/Simple_Matrix.hxx"
#include "sdpb/pmp/Polynomial_Vector_Matrix.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <array>
#include <vector>

namespace Sdpb
{
// The two matrices sampled with the weights of the positivity domain.
std::array<Simple_Matrix<BigFloat>, 2>
sample_bilinear_basis(const Polynomial_Vector_Matrix &matrix);

// The two matrices at the encoding points, orthonormal for the encoding
// scalings times the weights of the positivity domain, also for a block
// given with other bases.
std::array<Simple_Matrix<BigFloat>, 2>
sample_basis_at_encoding_points(const Polynomial_Vector_Matrix &matrix);

// The matrices with entries sqrt(s_k) q_m(x_k) for the even basis and
// sqrt(x_k s_k) q_m(x_k) for the odd one, given their polynomials q_m
std::array<Simple_Matrix<BigFloat>, 2>
sample_bilinear_basis(const std::array<Polynomial_Vector, 2> &bilinear_basis,
                      const std::vector<BigFloat> &sample_points,
                      const std::vector<BigFloat> &sample_scalings);

// The same for basis_sizes polynomials of degrees 0, 1, 2, ... orthonormal
// for the measures sum_k s_k delta(x - x_k) (even) and
// sum_k x_k s_k delta(x - x_k) (odd), so that the rows are orthonormal.
// Made by a recurrence on the rows, without polynomial coefficients: these
// lose most of the precision when the points range over many decades.
std::array<Simple_Matrix<BigFloat>, 2>
sample_orthonormal_basis(const std::array<size_t, 2> &basis_sizes,
                         const std::vector<BigFloat> &sample_points,
                         const std::vector<BigFloat> &sample_scalings);
}
