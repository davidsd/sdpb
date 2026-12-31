// Where the memory of a process lies on a node with several memory controllers
// (NUMA nodes).
#pragma once

#ifdef __linux__
#include <linux/mempolicy.h>
#include <sched.h>
#include <sys/syscall.h>
#include <unistd.h>
#endif
#include <cstdio>

#include <algorithm>
#include <fstream>
#include <string>

namespace Sdpb::kernels
{
#ifdef __linux__
// True if one of the processors in a list like "0-15,128-143" is in the set
inline bool has_processor_of(const cpu_set_t &set, std::istream &list)
{
  int first, last;
  while(list >> first)
    {
      last = first;
      if(list.peek() == '-')
        {
          list.ignore();
          list >> last;
        }
      for(int cpu = first; cpu <= std::min(last, CPU_SETSIZE - 1); ++cpu)
        if(CPU_ISSET(cpu, &set))
          return true;
      if(list.peek() != ',')
        return false;
      list.ignore();
    }
  return false;
}

#endif
// Deals the pages of all memory allocated from now on out to the controllers
// of the processors that this process may use. Called by Environment, before
// the first thread: threads take the setting over from the thread that starts
// them. All threads share the data, so no place is right for a page, and one
// controller must not serve them all.
//
// It also keeps Linux from moving pages. By default the kernel
// (kernel.numa_balancing) unmaps memory now and then to see which thread uses
// it, and with 128 threads the faults cost more than the products.
//
// Only the speed depends on it: where the system refuses, nothing changes.
inline void interleave_memory()
{
#ifdef __linux__
  cpu_set_t mine;
  if(sched_getaffinity(0, sizeof(mine), &mine) != 0)
    {
      std::perror("sched_getaffinity, leaving memory policy unchanged");
      return;
    }
  unsigned long controllers = 0;
  constexpr int max_controllers = 8 * sizeof(controllers);
  for(int n = 0; n < max_controllers; ++n)
    {
      std::ifstream list("/sys/devices/system/node/node" + std::to_string(n)
                         + "/cpulist");
      if(list && has_processor_of(mine, list))
        controllers |= 1UL << n;
    }
  if(controllers != 0)
    // The kernel reads one bit fewer than it is told
    if(syscall(SYS_set_mempolicy, MPOL_INTERLEAVE, &controllers,
               max_controllers + 1)
       != 0)
      std::perror("set_mempolicy, leaving memory policy unchanged");
#endif
}
}
