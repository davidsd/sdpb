#pragma once

#include <random>

namespace Sdpb::kernels
{
// Uniform on [-1, 1) to 53 bits. The conversion and arithmetic are exact,
// so all processes draw the same entries for a given seed.
inline double random_entry(std::mt19937_64 &random)
{
  return double(random() >> 11) * 0x1p-52 - 1;
}
}
