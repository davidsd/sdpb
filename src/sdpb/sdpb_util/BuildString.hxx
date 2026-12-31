#pragma once

#include <iostream>
#include <sstream>
#include <string>

namespace Sdpb
{
template <class... Args> std::string BuildString(const Args &...args)
{
  std::ostringstream stream;
  if constexpr(sizeof...(args) > 0)
    (stream << ... << args);
  return stream.str();
}
template <class... Args> void Output(const Args &...args)
{
  std::cout << BuildString(args...) << std::endl;
}
}
