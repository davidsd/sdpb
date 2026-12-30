#pragma once

#include <algorithm>
#include <cstddef>
#include <exception>
#include <thread>
#include <vector>

namespace Sdpb
{
// Calls f(begin, end) for ranges that divide [0, n), at most num_threads of
// them, each in a thread of its own. The calling thread does the first one.
// If a range throws, its exception is rethrown here after all threads have
// ended.
template <class F>
void parallel_for_ranges(const size_t n, const size_t num_threads, const F &f)
{
  const size_t num_ranges = std::max<size_t>(1, std::min(n, num_threads));
  std::vector<std::exception_ptr> errors(num_ranges);
  const auto run = [&](const size_t t) {
    try
      {
        f(n * t / num_ranges, n * (t + 1) / num_ranges);
      }
    catch(...)
      {
        errors[t] = std::current_exception();
      }
  };
  std::vector<std::thread> threads;
  for(size_t t = 1; t < num_ranges; ++t)
    threads.emplace_back(run, t);
  run(0);
  for(auto &thread : threads)
    thread.join();
  for(auto &error : errors)
    if(error)
      std::rethrow_exception(error);
}
}
