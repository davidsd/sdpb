#pragma once

#include <algorithm>
#include <chrono>
#include <cstdint>

namespace Sdpb
{
// A new process starts a new estimate at each precision. Before the
// first save, use the time to read the problem and starting point.
class Solver_Runtime
{
public:
  using Clock = std::chrono::high_resolution_clock;
  using Seconds = std::chrono::duration<double>;

  explicit Solver_Runtime(Clock::time_point start)
      : start(start), last_write(Clock::now() - start)
  {}

  void checkpoint_written(Clock::time_point begin)
  {
    last_write = Clock::now() - begin;
  }

  void iteration_finished(Clock::time_point begin)
  {
    longest = std::max(longest, Seconds(Clock::now() - begin));
  }

  // Another iteration and the final checkpoint are expected to end in time
  [[nodiscard]] bool has_time_for_iteration(int64_t max_runtime) const
  {
    return Seconds(Clock::now() - start + longest + last_write).count()
           < max_runtime;
  }

private:
  Clock::time_point start;
  Seconds last_write;
  Seconds longest{};
};
}
