#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/Damped_Rational.hxx"

#include <cstddef>
#include <vector>

namespace Sdpb
{
void check_sample_points(const std::vector<BigFloat> &points, size_t count);

// The default sample points of a block with this reduced prefactor
std::vector<Boost_Float>
sample_points(const size_t &num_points, const Damped_Rational &prefactor);

// The prefactor's values at the points
std::vector<Boost_Float>
sample_scalings(const std::vector<Boost_Float> &points,
                const Damped_Rational &damped_rational);
}
