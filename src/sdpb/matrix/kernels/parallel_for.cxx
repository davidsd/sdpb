#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"

#include <algorithm>
#include <mutex>
#include <numeric>

namespace Sdpb
{
void parallel_for(const size_t count, const std::function<void(size_t)> &body)
{
  // oneTBB joins the tasks before propagating the first exception.
  kernels::parallel_for(count, body);
}

void parallel_for_within_budget(const std::vector<size_t> &costs,
                                const size_t budget,
                                const std::function<void(size_t)> &body)
{
  std::vector<size_t> order(costs.size());
  std::iota(order.begin(), order.end(), size_t(0));
  std::stable_sort(
    order.begin(), order.end(),
    [&](const size_t a, const size_t b) { return costs[a] > costs[b]; });

  std::mutex mutex;
  size_t next = 0, num_running = 0, running_cost = 0;
  kernels::Task_Group group;
  // Called at the start and whenever a call has ended
  const std::function<void()> start_those_that_fit = [&] {
    const std::lock_guard<std::mutex> lock(mutex);
    while(next < order.size()
          && (num_running == 0
              || (running_cost <= budget
                  && costs[order[next]] <= budget - running_cost)))
      {
        const size_t i = order[next++];
        ++num_running;
        running_cost += costs[i];
        group.run([&, i] {
          body(i);
          {
            const std::lock_guard<std::mutex> lock(mutex);
            --num_running;
            running_cost -= costs[i];
          }
          start_those_that_fit();
        });
      }
  };
  start_those_that_fit();
  // Rethrows the first exception, after the calls that run have ended
  group.wait();
}
}
