#include "share_processors.hxx"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <thread>

#ifdef __linux__
#include <sched.h>
#include <unistd.h>
#endif

namespace Sdpb
{
namespace
{
constexpr int max_processors = 4096;

// 1 for each processor that a process may use, by default this one
std::vector<uint8_t> allowed_processors([[maybe_unused]] const int pid = 0)
{
  std::vector<uint8_t> result(max_processors, 0);
#ifdef __linux__
  std::vector<cpu_set_t> set(max_processors / CPU_SETSIZE);
  const size_t bytes = set.size() * sizeof(cpu_set_t);
  if(sched_getaffinity(pid, bytes, set.data()) == 0)
    {
      for(int cpu = 0; cpu < max_processors; ++cpu)
        result[cpu] = CPU_ISSET_S(cpu, bytes, set.data()) ? 1 : 0;
      return result;
    }
#endif
  // The system doesn't bind processes, or doesn't tell
  const int count = std::thread::hardware_concurrency();
  std::fill_n(result.begin(), std::clamp(count, 1, max_processors), 1);
  return result;
}
}

int num_allowed_processors()
{
  const auto allowed = allowed_processors();
  return std::count(allowed.begin(), allowed.end(), 1);
}

int num_processors_of_parent()
{
#ifdef __linux__
  const auto allowed = allowed_processors(getppid());
  return std::count(allowed.begin(), allowed.end(), 1);
#else
  return num_allowed_processors();
#endif
}

std::vector<int>
share_processors(const std::vector<std::vector<bool>> &may_use)
{
  std::vector<double> shares(may_use.size(), 0);
  const size_t num_processors = may_use.empty() ? 0 : may_use.front().size();
  for(size_t cpu = 0; cpu < num_processors; ++cpu)
    {
      const auto uses_cpu
        = [&](const std::vector<bool> &process) { return process.at(cpu); };
      const auto num_users
        = std::count_if(may_use.begin(), may_use.end(), uses_cpu);
      for(size_t process = 0; process < may_use.size(); ++process)
        if(uses_cpu(may_use[process]))
          shares[process] += 1.0 / num_users;
    }
  std::vector<int> result;
  result.reserve(shares.size());
  // 48 times 1/3 can be slightly less than 16
  for(const double share : shares)
    result.push_back(std::max(1, int(std::floor(share + 1e-6))));
  return result;
}

int share_node_processors(const mpi::Comm &node)
{
  const auto mine = allowed_processors();
  std::vector<uint8_t> all(size_t(node.Size()) * max_processors);
  MPI_Allgather(mine.data(), max_processors, MPI_UINT8_T, all.data(),
                max_processors, MPI_UINT8_T, node.comm);
  std::vector<std::vector<bool>> may_use;
  for(int process = 0; process < node.Size(); ++process)
    {
      const auto begin = all.begin() + size_t(process) * max_processors;
      may_use.emplace_back(begin, begin + max_processors);
    }
  return share_processors(may_use).at(node.Rank());
}
}
