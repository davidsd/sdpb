#pragma once

#include <optional>
#include <ostream>
#include <string>
#include <boost/optional.hpp>

namespace Sdpb
{
struct Memory_Limit
{
  // Value passed to command line
  std::string str{};
  // Only an explicit zero means unlimited. A percentage that cannot
  // be resolved has no byte count until the caller supplies a limit.
  std::optional<size_t> bytes;
  static constexpr auto unresolved = std::nullopt;
  static constexpr size_t unlimited = 0;

  size_t limit_or_infinite() const;
  friend std::ostream &operator<<(std::ostream &os, const Memory_Limit &m);
};

// Converts string containing memory size in [kilo|mega|giga]bytes
// into number of bytes, e.g.:
// 100 or 100B -> 100
// 100K or 100KB -> 102400
// 100M or 100MB -> 104857600
// 100G or 100GB -> 107374182400
//
// Also supports percents of the available memory (measured at program start,
// see Environment::initial_node_mem_available()), e.g.
// 80% -> 0.8 * mem_available_bytes
//
// Can be passed as a translator to get() and put() of boost::property_tree::ptree.
struct String_To_Memory_Limit_Translator
{
  typedef std::string internal_type;
  typedef Memory_Limit external_type;

  const size_t mem_available_bytes;

  explicit String_To_Memory_Limit_Translator(size_t mem_available_bytes);

  Memory_Limit from_string(const std::string &s) const;

  boost::optional<Memory_Limit> get_value(const std::string &s) const;

  std::string put_value(const Memory_Limit &value);
};
}
