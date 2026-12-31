#pragma once
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include <El.hpp>

namespace Sdpb
{
inline Boost_Float to_Boost_Float(const El::BigFloat &x)
{
  return to_Boost_Float(BigFloat(x.gmp_float));
}
inline El::BigFloat to_El_BigFloat(const BigFloat &x)
{
  El::BigFloat result;
  result.gmp_float = x.gmp_float;
  return result;
}
inline El::BigFloat to_El_BigFloat(const Boost_Float &x)
{
  El::BigFloat result;
  result.gmp_float = to_BigFloat(x).gmp_float;
  return result;
}
inline std::vector<El::BigFloat>
to_El_BigFloat_Vector(const std::vector<Boost_Float> &values)
{
  std::vector<El::BigFloat> result;
  result.reserve(values.size());
  for(const auto &x : values)
    result.push_back(to_El_BigFloat(x));
  return result;
}
inline std::vector<Boost_Float>
to_Boost_Float_Vector(const std::vector<El::BigFloat> &values)
{
  std::vector<Boost_Float> result;
  result.reserve(values.size());
  for(const auto &x : values)
    result.push_back(to_Boost_Float(x));
  return result;
}
}
