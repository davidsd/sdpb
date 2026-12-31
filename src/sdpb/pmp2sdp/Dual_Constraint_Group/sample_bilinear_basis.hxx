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

// The matrices with entries sqrt(s_k) q_m(x_k) for the even basis and
// sqrt(x_k s_k) q_m(x_k) for the odd one, given their polynomials q_m
std::array<Simple_Matrix<BigFloat>, 2>
sample_bilinear_basis(const std::array<Polynomial_Vector, 2> &bilinear_basis,
                      const std::vector<BigFloat> &sample_points,
                      const std::vector<BigFloat> &sample_scalings);
}
