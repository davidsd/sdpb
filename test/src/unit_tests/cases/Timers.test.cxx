#include <unistd.h>
#include "sdpb/sdpb_util/Timers/Timers.hxx"
#include "sdpb/matrix/kernels/Array.hxx"
#include "unit_tests/util/environment.hxx"
#include "unit_tests/util/util.hxx"

#include <filesystem>
#include <fstream>
#include <optional>
#include <sstream>

namespace Sdpb
{
// What a profile holds at --verbosity debug and below it.
// A temporary file per rank, removed at the end.
namespace
{
std::string profile_of(const Timers &timers)
{
  const auto path = std::filesystem::temp_directory_path()
                    / ("Timers.test." + std::to_string(El::mpi::Rank()) + "."
                       + std::to_string(::getpid()));
  timers.write_profile(path);
  std::ifstream in(path);
  std::stringstream ss;
  ss << in.rdbuf();
  std::filesystem::remove(path);
  return ss.str();
}
bool has(const std::string &profile, const std::string &name)
{
  return profile.find("\"" + name + "\"") != std::string::npos;
}
}

TEST_CASE("Timers")
{
  SECTION("at --verbosity debug, every finished timer stays in the profile")
  {
    Timers timers(Verbosity::debug);
    {
      Scoped_Timer outer(timers, "outer");
      Scoped_Timer inner(timers, "inner");
    }
    const auto profile = profile_of(timers);
    REQUIRE(has(profile, "outer"));
    REQUIRE(has(profile, "outer.inner"));
  }
  SECTION("below --verbosity debug, finished timers go, running ones stay")
  {
    Timers timers(GENERATE(Verbosity::none, Verbosity::regular));
    Scoped_Timer outer(timers, "outer");
    for(int i = 0; i < 3; ++i)
      {
        Scoped_Timer iter(timers, "iter_" + std::to_string(i));
        Scoped_Timer step(timers, "step");
        // A timer stopped before it is destroyed goes too
        step.stop();
      }
    const auto profile = profile_of(timers);
    REQUIRE(has(profile, "outer"));
    REQUIRE_FALSE(has(profile, "outer.iter_0"));
    REQUIRE_FALSE(has(profile, "outer.iter_2.step"));
  }
  SECTION("below --verbosity debug: a timer destroyed before a later sibling")
  {
    // Scoped_Timers need not be destroyed in the reverse order of creation:
    // each Scoped_Timer must erase its own entry, not the last one.
    Timers timers;
    std::optional<Scoped_Timer> first, second;
    first.emplace(timers, "first");
    first->stop();
    second.emplace(timers, "second");
    REQUIRE(has(profile_of(timers), "first"));

    first.reset();
    auto profile = profile_of(timers);
    REQUIRE_FALSE(has(profile, "first"));
    REQUIRE(has(profile, "second"));

    second.reset();
    REQUIRE_FALSE(has(profile_of(timers), "second"));
  }
}

TEST_CASE("Peak matrix memory counts overlapping allocations on one node")
{
  const auto &env = Test_Util::environment();
  using Piece = kernels::Array<char>;
  // One page on each process before both solves. Include any other live
  // matrices belonging to the caller.
  const size_t before
    = mpi::AllReduce(kernels::Memory_Pool::instance().bytes_in_use(), mpi::SUM,
                     env.comm_shared_mem);
  Piece persistent(4096, 1);
  const size_t initial = before + 4096 * size_t(env.comm_shared_mem.Size());
  const int last = env.num_nodes() - 1;
  for(const size_t bytes : {16384u, 8192u})
    {
      Timers timers(env, Verbosity::regular);
      Scoped_Timer outer(timers, "outer");
      timers.start_tracking_matrix_memory(env);
      // A different process can set an earlier peak. Its freed pages
      // must not contribute to the later one.
      if(env.comm_shared_mem.Rank() == 0)
        {
          Piece previous(4096, 1);
        }
      mpi::Barrier();
      {
        Scoped_Timer inner(timers, "inner");
        if(env.node_index() == last
           && env.comm_shared_mem.Rank() == env.comm_shared_mem.Size() - 1)
          {
            Piece a(bytes, 1), b(5000, 1); // rounds to two pages
          }
        Scoped_Timer later(timers, "later");
      }
      const auto peak = timers.matrix_memory_peak();
      const auto expected = mpi::AllReduce(
        initial + (env.node_index() == last ? bytes + 8192 : 0), mpi::MAX);
      CHECK(peak.bytes == expected);
      CHECK(peak.node == last);
      CHECK(peak.timer == "outer.inner");
    }
}
}
