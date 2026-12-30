#pragma once

#include "sdpb/sdpb_util/BuildString.hxx"
#include <iomanip>

namespace Sdpb
{
// Pretty print memory size given in bytes.
// Examples:
// also_print_exact=false:
// - 100 B
// - 3.1 KiB
// - 1250.0 GiB
// also_print_exact=true:
// - 100 B
// - 3.1 KiB (3180 bytes)
inline std::string
pretty_print_bytes(const size_t bytes, const bool also_print_exact = false)
{
  if(bytes < 1024)
    return BuildString(bytes, " B");
  double value = bytes;

  std::string unit;
  for(const auto curr_unit : {"KiB", "MiB", "GiB"})
    {
      value /= 1024;
      unit = curr_unit;
      if(value < 1024)
        break;
    }

  std::ostringstream os;
  os << std::fixed << std::setprecision(1) << value << " " << unit;
  if(also_print_exact)
    os << " (" << bytes << " bytes)";
  return os.str();
}
}
