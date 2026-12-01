#pragma once

#include <cstdlib>
#include <initializer_list>
#include <string>
#include <utility>
#include <vector>

namespace Test_Util
{
  // Sets environment variables for one test section (SDPB_TEST_HOOKS, ...)
  // and unsets them at its end, even if it fails.
  // A variable already set is restored.
  struct Env_Guard
  {
    std::vector<std::pair<std::string, std::string>> saved;
    std::vector<std::string> unset_names;
    explicit Env_Guard(
      const std::vector<std::pair<std::string, std::string>> &vars)
    {
      for(const auto &[name, value] : vars)
        {
          if(const char *old = std::getenv(name.c_str()))
            saved.emplace_back(name, old);
          else
            unset_names.push_back(name);
          setenv(name.c_str(), value.c_str(), 1);
        }
    }
    ~Env_Guard()
    {
      for(const auto &name : unset_names)
        unsetenv(name.c_str());
      for(const auto &[name, value] : saved)
        setenv(name.c_str(), value.c_str(), 1);
    }
    // A braced list of pairs, e.g. Env_Guard g({{"SDPB_TEST_HOOKS", "a,b"}}). With only the vector constructor, gcc 10 (Expanse)
    // finds {{"K", "V"}} ambiguous: the inner braces of two literals also make a vector from two const char* iterators, which
    // the deleted copy constructor would take. An initializer_list constructor is preferred for a braced list.
    Env_Guard(std::initializer_list<std::pair<std::string, std::string>> vars)
        : Env_Guard(std::vector<std::pair<std::string, std::string>>(vars))
    {}
    Env_Guard(const Env_Guard &) = delete;
    Env_Guard &operator=(const Env_Guard &) = delete;
  };
}
