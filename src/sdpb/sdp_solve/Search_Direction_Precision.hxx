#pragma once

#include "sdpb/sdpb_util/assert.hxx"

#include <ostream>
#include <string>

namespace Sdpb
{
// The matrices that are used only to compute the search direction: the Cholesky
// factors L of the Schur complement S, P = L^-1 B, and Q = P^T P. All others
// always have --precision.
enum class Search_Direction_Precision
{
  // Only as many bits as the direction needs (Direction_Accuracy.hxx)
  reduced,
  // --precision
  full
};

inline Search_Direction_Precision
to_search_direction_precision(const std::string &name)
{
  if(name == "reduced")
    return Search_Direction_Precision::reduced;
  if(name == "full")
    return Search_Direction_Precision::full;
  SDPB_RUNTIME_ERROR("--searchDirectionPrecision must be 'reduced' or 'full', "
                     "and not a number of bits: ",
                     name);
}

inline std::string to_string(const Search_Direction_Precision precision)
{
  switch(precision)
    {
    case Search_Direction_Precision::reduced: return "reduced";
    case Search_Direction_Precision::full: return "full";
    }
  SDPB_LOGIC_ERROR("Unknown Search_Direction_Precision: ",
                   static_cast<int>(precision));
}

inline std::ostream &
operator<<(std::ostream &os, const Search_Direction_Precision precision)
{
  return os << to_string(precision);
}
}
