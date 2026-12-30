#include "Memory_Limit.hxx"

#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/ostream/pretty_print_bytes.hxx"

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <sstream>

namespace Sdpb
{
size_t Memory_Limit::limit_or_infinite() const
{
  SDPB_ASSERT(bytes, "Cannot resolve maxMemory ", str,
              " without available memory. Supply a limit in bytes.");
  if(*bytes == unlimited)
    return std::numeric_limits<size_t>::max();
  return *bytes;
}
String_To_Memory_Limit_Translator::String_To_Memory_Limit_Translator(
  const size_t mem_available_bytes)
    : mem_available_bytes(mem_available_bytes)
{}
Memory_Limit
String_To_Memory_Limit_Translator::from_string(const std::string &s) const
{
  char *end;
  errno = 0;
  const long double number = std::strtold(s.c_str(), &end);
  SDPB_ASSERT(end != s.c_str() && errno != ERANGE && std::isfinite(number)
                && number >= 0,
              "Cannot parse memory size: ", s);
  std::istringstream units(s.substr(end - s.c_str()));
  std::string suffix, extra;
  units >> suffix;
  SDPB_ASSERT(!(units >> extra), "Unexpected text after memory size: ", s);

  long double factor;
  if(suffix.empty() || suffix == "B")
    factor = 1;
  else if(suffix == "K" || suffix == "KB" || suffix == "KiB")
    factor = 1024;
  else if(suffix == "M" || suffix == "MB" || suffix == "MiB")
    factor = 1024 * 1024;
  else if(suffix == "G" || suffix == "GB" || suffix == "GiB")
    factor = 1024 * 1024 * 1024;
  else if(suffix == "%")
    {
      SDPB_ASSERT(number == 0 || mem_available_bytes != 0,
                  "No available memory, cannot compute memory limit = ", s);
      factor = mem_available_bytes / 100.L;
    }
  else
    SDPB_RUNTIME_ERROR("Cannot parse memory size: \"", s, "\"");

  if(number == 0)
    return {s, Memory_Limit::unlimited};
  const long double bytes = number * factor;
  SDPB_ASSERT(
    bytes >= 1 && bytes < std::ldexp(1.L, std::numeric_limits<size_t>::digits),
    "Memory size out of range: ", s);
  return {s, static_cast<size_t>(bytes)};
}
boost::optional<Memory_Limit>
String_To_Memory_Limit_Translator::get_value(const std::string &s) const
{
  return from_string(s);
}
std::string
String_To_Memory_Limit_Translator::put_value(const Memory_Limit &value)
{
  return value.str;
}
std::ostream &operator<<(std::ostream &os, const Memory_Limit &m)
{
  if(!m.bytes)
    return os << m.str << " (unresolved)";
  return os << m.str << " (" << pretty_print_bytes(*m.bytes) << ")";
}
}
