#pragma once

// SDPB's test hooks: one environment variable for all of them,
//
//   SDPB_TEST_HOOKS=name[=value][,name[=value]...]
//
// A hook forces a path that a test needs (SDPB's CTest runs the reference
// paths of the default methods through them). Without the variable, or with
// it empty, every call runs exactly as it would without hooks. Every name must
// be one of known() below: an unknown name is an error, so a misspelt hook
// cannot silently do nothing. A bare name has the value "1". Values may not
// contain ','.

#include "assert.hxx"

#include <cstdlib>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace test_hooks
{
  struct Known_Hook
  {
    const char *name;
    const char *what;
  };
  inline const std::vector<Known_Hook> &known()
  {
    static const std::vector<Known_Hook> k{
      // The default methods are the behaviour; these hooks run the
      // reference paths they replaced (SDPB's CTest compares the two)
      {"no_fixed_width",
       ": El's BigFloat kernels for the pairings, the search direction, the "
       "Schur complement, the products, the constraint sums and the "
       "Cholesky factors of X and Y"},
      {"fixed_width_limbs",
       "=N: the fixed-width kernels on N 64-bit limbs, 2 to 16 (default: "
       "GMP's limb count of the precision)"},
      {"full_input_digits",
       ": decimal inputs converted with all their digits, not cut to the "
       "working precision + 20 guard digits"},
      {"no_shared_block_solve",
       ": each block's L^-1 B and P's residues by the block's own ranks, "
       "not shared among the ranks of the node"},
      // tuning numbers that change no result, set small in tests
      {"trsm_pool_chunk",
       "=N: columns per claimed piece of the node-shared L^-1 B solve "
       "(default 64)"},
      {"trsm_pool_residue_chunk",
       "=N: columns per claimed piece of P's node-shared residues (default "
       "32)"},
    };
    return k;
  }

  inline std::vector<std::pair<std::string, std::string>>
  parse(const std::string &text)
  {
    std::vector<std::pair<std::string, std::string>> hooks;
    size_t begin = 0;
    while(begin <= text.size())
      {
        size_t end = text.find(',', begin);
        if(end == std::string::npos)
          end = text.size();
        const std::string item = text.substr(begin, end - begin);
        begin = end + 1;
        if(item.empty())
          continue;
        const size_t eq = item.find('=');
        std::string name = item.substr(0, eq),
                    value = eq == std::string::npos ? "1" : item.substr(eq + 1);
        bool found = false;
        for(const auto &k : known())
          found = found || name == k.name;
        std::string names;
        for(const auto &k : known())
          names += std::string(" ") + k.name;
        ASSERT(found, "SDPB_TEST_HOOKS: unknown hook '", name,
               "' (known:", names, ")");
        hooks.emplace_back(std::move(name), std::move(value));
      }
    return hooks;
  }

  // The value of hook `name` (must be a known one), or nothing when it is not
  // set. The environment is read at every call: tests set it in-process.
  inline std::optional<std::string> get(const std::string &name)
  {
    bool found = false;
    for(const auto &k : known())
      found = found || name == k.name;
    ASSERT(found, "test_hooks::get: unknown hook ", name);
    const char *text = std::getenv("SDPB_TEST_HOOKS");
    if(text == nullptr)
      return std::nullopt;
    std::optional<std::string> value;
    for(auto &[n, v] : parse(text))
      if(n == name)
        value = v;
    return value;
  }
  inline bool on(const std::string &name) { return get(name).has_value(); }

  // Stops the call (on every rank: each reads the same environment) when
  // SDPB_TEST_HOOKS names an unknown hook
  inline void check_environment()
  {
    if(const char *text = std::getenv("SDPB_TEST_HOOKS"))
      parse(text);
  }
}
