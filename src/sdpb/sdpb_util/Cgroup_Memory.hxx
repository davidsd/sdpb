#pragma once

#include <cstddef>
#include <filesystem>
#include <optional>

namespace Sdpb
{
// What the control groups (cgroups) of this process allow it to use, in bytes.
//
// Slurm and other batch systems limit the memory of a job in this way, and the
// system kills processes of a job that goes above its limit. /proc/meminfo
// doesn't show the limit: it describes the whole node.
struct Cgroup_Memory
{
  // The smallest limit among the process's group and the groups around it
  size_t limit;
  // What all these groups together have left. As in MemAvailable, memory that
  // only keeps the contents of files counts as available.
  size_t available;

  // Empty if there is no limit, or none that can be read (as on macOS).
  // Version 1 of cgroups can show a huge number if there is no limit.
  // Tests give another root, with files of their own.
  static std::optional<Cgroup_Memory>
  read(const std::filesystem::path &root = "/");
};
}
