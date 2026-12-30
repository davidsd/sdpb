#include "sdpb/sdpb_util/Cgroup_Memory.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <unistd.h>

#include <cstdlib>
#include <fstream>
#include <string>
#include <system_error>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
fs::path make_temporary_directory()
{
  auto path = (fs::temp_directory_path() / "sdpb-cgroup-XXXXXX").string();
  REQUIRE(mkdtemp(path.data()) != nullptr);
  return path;
}

// A new folder with made-up system files, removed at the end
struct System_Files
{
  const fs::path root = make_temporary_directory();

  System_Files() = default;
  System_Files(const System_Files &) = delete;
  System_Files &operator=(const System_Files &) = delete;
  ~System_Files()
  {
    std::error_code ignored;
    fs::remove_all(root, ignored);
  }

  void write(const fs::path &path, const std::string &text) const
  {
    fs::create_directories((root / path).parent_path());
    std::ofstream file(root / path);
    file << text;
    REQUIRE(file.good());
  }
  void check(const size_t limit, const size_t available) const
  {
    const auto memory = Cgroup_Memory::read(root);
    REQUIRE(memory.has_value());
    CHECK(memory->limit == limit);
    CHECK(memory->available == available);
  }
};
}

TEST_CASE("Cgroup_Memory")
{
  const System_Files files;

  SECTION("No limit")
  {
    CHECK(!Cgroup_Memory::read(files.root).has_value());
    files.write("proc/self/cgroup", "0::/user/session\n");
    CHECK(!Cgroup_Memory::read(files.root).has_value());
    files.write("sys/fs/cgroup/user/session/memory.max", "max\n");
    files.write("sys/fs/cgroup/user/session/memory.current", "100\n");
    CHECK(!Cgroup_Memory::read(files.root).has_value());
  }
  SECTION("Version 2: the job is limited, not the step in it")
  {
    files.write("proc/self/cgroup", "0::/slurm/job_1/step_0\n");
    files.write("sys/fs/cgroup/slurm/job_1/step_0/memory.max", "max\n");
    files.write("sys/fs/cgroup/slurm/job_1/step_0/memory.current", "900\n");
    files.write("sys/fs/cgroup/slurm/job_1/memory.max", "4000\n");
    files.write("sys/fs/cgroup/slurm/job_1/memory.current", "1500\n");
    files.write("sys/fs/cgroup/slurm/job_1/memory.stat",
                "anon 1000\nfile 450\nshmem 50\n"
                "inactive_file 300\nactive_file 100\n");
    // 1500 - 300 - 100 are in use
    files.check(4000, 2900);

    INFO("A larger group can have less left than the job");
    files.write("sys/fs/cgroup/slurm/memory.max", "10000\n");
    files.write("sys/fs/cgroup/slurm/memory.current", "9000\n");
    files.check(4000, 1000);
  }
  SECTION("Version 1, beside version 2 for other things")
  {
    files.write("proc/self/cgroup", "11:cpuset:/slurm/job_1\n"
                                    "5:cpuacct,memory:/slurm/job_1\n"
                                    "1:name=systemd:/other\n"
                                    "0::/other\n");
    const std::string memory = "sys/fs/cgroup/memory/";
    files.write(memory + "memory.limit_in_bytes", "9223372036854771712\n");
    files.write(memory + "memory.usage_in_bytes", "5000\n");
    files.write(memory + "slurm/job_1/memory.limit_in_bytes", "4000\n");
    files.write(memory + "slurm/job_1/memory.usage_in_bytes", "1500\n");
    files.write(memory + "slurm/job_1/memory.stat",
                "inactive_file 1\nactive_file 1\n"
                "total_inactive_file 300\ntotal_active_file 100\n");
    // Not the memory group of this process
    files.write(memory + "other/memory.limit_in_bytes", "10\n");
    files.check(4000, 2900);
  }
  SECTION("More in use than allowed")
  {
    files.write("proc/self/cgroup", "0::/job\n");
    files.write("sys/fs/cgroup/job/memory.max", "4000\n");
    files.write("sys/fs/cgroup/job/memory.current", "4100\n");
    files.check(4000, 0);
  }
}
}
