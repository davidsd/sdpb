#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <optional>
#include <vector>

namespace Sdpb
{
// A program without a normalization has n = (1, 0, ..., 0)
inline std::vector<BigFloat> normalization_or_trivial(
  const std::optional<std::vector<BigFloat>> &normalization,
  const size_t num_components)
{
  if(normalization.has_value())
    return normalization.value();
  std::vector<BigFloat> trivial(num_components, BigFloat(0));
  trivial.at(0) = 1;
  return trivial;
}
}
