// The threads of one process. This is the only file that knows the runtime
// (oneTBB).
#pragma once

#include <tbb/blocked_range.h>
#include <tbb/global_control.h>
#include <tbb/parallel_for.h>
#include <tbb/partitioner.h>
#include <tbb/task_arena.h>
#include <tbb/task_group.h>

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <exception>

namespace Sdpb::kernels
{
// Sets the number of threads while it lives. Made by Thread_Limit (../resources.hxx).
class Threads
{
  tbb::global_control control;

public:
  explicit Threads(const int count)
      : control(tbb::global_control::max_allowed_parallelism, count)
  {}
};

// Call from the main thread after all parallel work. Otherwise oneTBB
// detaches workers during static destruction, which can crash at exit.
inline void wait_for_workers() noexcept
{
  try
    {
      tbb::task_scheduler_handle scheduler{tbb::attach{}};
      tbb::finalize(scheduler);
    }
  catch(const std::exception &e)
    {
      std::fprintf(stderr, "Failed to finalize oneTBB (%s)\n", e.what());
    }
}

// The processors that this process may use
inline int num_processors()
{
  return tbb::this_task_arena::max_concurrency();
}
// The threads that compute: as many as asked for, but no more than the
// processors
inline int num_threads()
{
  return std::min(num_processors(),
                  int(tbb::global_control::active_value(
                    tbb::global_control::max_allowed_parallelism)));
}

// body(i) for i = 0 .. n - 1, each a task of its own. It may be called inside a
// body: threads that are free join in. Every i must be worth the cost of a
// task (some microseconds).
template <class Body> void parallel_for(const size_t n, const Body &body)
{
  if(n == 1)
    body(size_t(0));
  else
    tbb::parallel_for(
      tbb::blocked_range<size_t>(0, n, 1),
      [&](const tbb::blocked_range<size_t> &range) {
        for(size_t i = range.begin(); i != range.end(); ++i)
          body(i);
      },
      tbb::simple_partitioner());
}

// Tasks that can start others. wait() rethrows the first exception.
using Task_Group = tbb::task_group;

// body(i) for i = 0 .. n - 1: the pieces of one kernel, on the thread that
// calls it and on those that are free. That thread does nothing else until the
// last piece is done, so that a long task of another block can't hold up this
// one.
template <class Body> void parallel_pieces(const size_t n, const Body &body)
{
  if(n == 0)
    return;
  if(n == 1)
    {
      body(size_t(0));
      return;
    }
  tbb::this_task_arena::isolate([&] { parallel_for(n, body); });
}

// body(first, count) for consecutive parts of 0 .. n - 1, each a piece of one
// kernel. count = per_task, but less for the last part
template <class Body>
void parallel_for_chunks(const size_t n, const size_t per_task,
                         const Body &body)
{
  parallel_pieces((n + per_task - 1) / per_task, [&](const size_t task) {
    const size_t first = task * per_task;
    body(first, std::min(per_task, n - first));
  });
}
}
