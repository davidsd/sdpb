#include "sdpb/sdpb_util/share_processors.hxx"
#include "sdpb/solve/launch.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <iostream>
#include <sstream>
#include <string>

#ifdef __linux__
#include <sched.h>

namespace Sdpb
{
namespace
{
// What is printed to standard error on this rank
std::string warning()
{
  const Environment env;
  const std::ostringstream buffer;
  auto *const old_buffer = std::cerr.rdbuf(buffer.rdbuf());
  warn_if_bound_to_one_core(env);
  std::cerr.rdbuf(old_buffer);
  return buffer.str();
}
}

TEST_CASE("warn_if_bound_to_one_core")
{
  cpu_set_t all;
  REQUIRE(sched_getaffinity(0, sizeof(all), &all) == 0);
  if(CPU_COUNT(&all) <= 2 || num_processors_of_parent() <= mpi::Size())
    SKIP("Needs more processors");
  INFO("Several processes that share all processors, or one that has them");
  CHECK(warning().empty());

  int first = 0;
  while(!CPU_ISSET(first, &all))
    ++first;
  cpu_set_t one;
  CPU_ZERO(&one);
  CPU_SET(first, &one);
  REQUIRE(sched_setaffinity(0, sizeof(one), &one) == 0);
  const auto text = warning();
  REQUIRE(sched_setaffinity(0, sizeof(all), &all) == 0);
  // Places new memory near all processors again
  const Environment env;
  if(mpi::Rank() != 0)
    {
      CHECK(text.empty());
      return;
    }
  CHECK_THAT(text, Catch::Matchers::StartsWith("Warning: SDPB uses "));
  CHECK_THAT(text, Catch::Matchers::ContainsSubstring(
                     "of the " + std::to_string(num_processors_of_parent())
                     + " processors"));
}
}
#endif
