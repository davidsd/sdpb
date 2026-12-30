#pragma once

#include "Polynomial_Vector_Matrix.hxx"
#include "sdpb/sdpb_util/Damped_Rational.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstddef>
#include <vector>

// Encoding points (pmp2sdp --encodingPoints).
//
// The polynomials of a block of degree d are defined by their values at its
// d + 1 sample points. The SDP can be written at any other d + 1 points y_k >=
// 0, with any scalings w_k > 0: the rows of B and c at y_k are w_k times the
// interpolating polynomials at y_k, and the bilinear bases are orthonormal for
// the measures sum_k w_k delta(x - y_k) (even) and sum_k w_k y_k delta(x - y_k)
// (odd). The polynomial program, its feasible set and its optimum stay the
// same; only the coordinates of the SDP change.
//
// A block on an interval [a,b] stays at its sample points, with its sample
// scalings: these points already condition it well, and the measure below
// belongs to the half-line. Its bilinear bases are orthonormal for w_k times
// the weights of the interval (Closed_Interval::weights()).

namespace Sdpb
{
struct Encoding_Points
{
  std::vector<BigFloat> points, scalings;
};

// The points and scalings that integrate exactly against the measure of the
// block's reduced prefactor on the half-line. With p_i <= 0 its poles, m of
// them nonzero, a = scale, and
//
//   g(x)   = prod_i (x + |p_i|) (x + a)^e,   e = d + 1 - m,
//   N_g(x) = (2/pi) [ sum_i atan sqrt(x/|p_i|) + e atan sqrt(x/a) ],
//   P_g(x) = (g(x)/pi) [ sum_i sqrt|p_i| / (x + |p_i|)
//                        + e sqrt(a) / (x + a) ],
//
// the points solve N_g(y_k) = k - 1/2 for k = 1..d+1, and w_k = 1 / P_g(y_k).
// Then sum_k w_k p(y_k) = int_0^inf p dx / (sqrt(x) g(x)) for every polynomial
// p of degree <= d. A pole at x = 0 has no finite measure of this kind: it is
// counted in (x + a)^e.
Encoding_Points
pole_quadrature_encoding_points(const Damped_Rational &reduced_prefactor,
                                size_t num_points, const BigFloat &scale);

// The scale a used for a block: the median |p_i|, 10 without poles
BigFloat encoding_points_scale(const Damped_Rational &reduced_prefactor);

// Checks the points and scalings, and sets m.encoding_points and
// m.encoding_scalings
void set_encoding_points(Polynomial_Vector_Matrix &m,
                         Encoding_Points encoding_points);
// The same for a block on an interval: its sample points and scalings
void keep_sample_points(Polynomial_Vector_Matrix &m);
}
