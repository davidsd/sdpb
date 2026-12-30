#pragma once

#include <cstddef>
#include <iterator>
#include <vector>

namespace Sdpb
{
template <class T>
size_t max_normalization_index(const std::vector<T> &normalization)
{
  auto max_normalization(normalization.begin());
  for(auto n(normalization.begin()); n != normalization.end(); ++n)
    {
      if(Abs(*n) > Abs(*max_normalization))
        {
          max_normalization = n;
        }
    }
  return std::distance(normalization.begin(), max_normalization);
}
}
