#include "sdpb/sdp_solve/SDP_Solver/run/Solver_Runtime.hxx"

#include <catch2/catch_amalgamated.hpp>

namespace Sdpb
{
// Every time is given as one in the past, so the test doesn't wait.
// 10 s is the slack for a slow machine.
TEST_CASE("Solver_Runtime")
{
  using namespace std::chrono_literals;
  const auto ago
    = [](const auto time) { return Solver_Runtime::Clock::now() - time; };
  const auto fits_only_above
    = [](const Solver_Runtime &runtime, const int64_t seconds) {
        CHECK_FALSE(runtime.has_time_for_iteration(seconds));
        CHECK(runtime.has_time_for_iteration(seconds + 10));
      };

  Solver_Runtime runtime(ago(1000s));
  INFO("The first save is expected to take as long as it took to read the "
       "problem");
  fits_only_above(runtime, 2000);

  INFO("A slow save has to fit in what is left, and a quick one after it");
  runtime.checkpoint_written(ago(300s));
  fits_only_above(runtime, 1300);
  runtime.checkpoint_written(ago(100s));
  fits_only_above(runtime, 1100);

  INFO("So does the longest iteration, not the last one");
  runtime.iteration_finished(ago(50s));
  runtime.iteration_finished(ago(20s));
  fits_only_above(runtime, 1150);
}
}
