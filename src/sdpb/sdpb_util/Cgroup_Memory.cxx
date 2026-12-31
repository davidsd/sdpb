#include "Cgroup_Memory.hxx"

#include <algorithm>
#include <fstream>
#include <string>

namespace fs = std::filesystem;

namespace Sdpb
{
namespace
{
// Where the system shows the memory of a group, in versions 1 and 2 of cgroups
struct File_Names
{
  fs::path groups, limit, usage;
  // Fields of memory.stat. Their sum is the memory that keeps file contents,
  // for the group and the groups in it.
  std::string active_file, inactive_file;
};
const File_Names version_1{"sys/fs/cgroup/memory", "memory.limit_in_bytes",
                           "memory.usage_in_bytes", "total_active_file",
                           "total_inactive_file"};
const File_Names version_2{"sys/fs/cgroup", "memory.max", "memory.current",
                           "active_file", "inactive_file"};

// Empty if there is no such file, or no number in it ("max" is no limit)
std::optional<size_t> read_number(const fs::path &path)
{
  std::ifstream file(path);
  size_t number;
  if(file >> number)
    return number;
  return std::nullopt;
}

size_t read_file_memory(const fs::path &stat_path, const File_Names &names)
{
  std::ifstream file(stat_path);
  std::string field;
  size_t bytes, sum = 0;
  while(file >> field >> bytes)
    {
      if(field == names.active_file || field == names.inactive_file)
        sum += bytes;
    }
  return sum;
}

std::optional<Cgroup_Memory>
read_group(const fs::path &folder, const File_Names &names)
{
  const auto limit = read_number(folder / names.limit);
  if(!limit.has_value())
    return std::nullopt;
  const size_t usage = read_number(folder / names.usage).value_or(0);
  const size_t files = read_file_memory(folder / "memory.stat", names);
  const size_t used = usage - std::min(usage, files);
  return Cgroup_Memory{limit.value(),
                       limit.value() - std::min(limit.value(), used)};
}
}

std::optional<Cgroup_Memory> Cgroup_Memory::read(const fs::path &root)
{
  std::optional<Cgroup_Memory> result;
  // Lines "<number>:<controllers>:<path of the group>". Version 2 has no
  // controllers there. A system can use both versions, one of them for memory.
  std::ifstream groups(root / "proc/self/cgroup");
  std::string number, controllers, path;
  while(std::getline(groups, number, ':')
        && std::getline(groups, controllers, ':')
        && std::getline(groups, path))
    {
      const bool has_memory
        = ("," + controllers + ",").find(",memory,") != std::string::npos;
      if(!has_memory && !controllers.empty())
        continue;
      const auto &names = has_memory ? version_1 : version_2;
      // The group, and those around it
      for(fs::path group = path;; group = group.parent_path())
        {
          const auto memory
            = read_group(root / names.groups / group.relative_path(), names);
          if(memory.has_value())
            {
              if(!result.has_value())
                result = memory;
              result->limit = std::min(result->limit, memory->limit);
              result->available
                = std::min(result->available, memory->available);
            }
          if(!group.has_relative_path())
            break;
        }
    }
  return result;
}
}
