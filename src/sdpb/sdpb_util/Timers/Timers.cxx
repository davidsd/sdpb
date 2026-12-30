#include "sdpb/sdpb_util/BuildString.hxx"
#include "Timers.hxx"

#include "sdpb/matrix/kernels/Memory_Pool.hxx"
#include "sdpb/sdpb_util/Proc_Meminfo.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/make_directories.hxx"
#include <fstream>

namespace Sdpb
{
namespace
{
// Convert bytes to gibibytes
double to_GiB(const size_t bytes)
{
  return static_cast<double>(bytes) / 1024 / 1024 / 1024;
}
}

Timers::Timers() : Timers(Verbosity::regular) {}
Timers::Timers(const Verbosity &verbosity)
    : verbosity(verbosity), keep_finished_timers(verbosity >= Verbosity::debug)
{}
Timers::Timers(const Environment &env, const Verbosity &verbosity)
    : Timers(verbosity)
{
  if(env.comm_shared_mem.Rank() != 0)
    {
      // Print info only from the first rank on a node
      this->verbosity = Verbosity::none;
      if(env.num_nodes() != 1)
        node_debug_prefix = BuildString("node=", env.node_index(), " ");
    }
}

Timers::~Timers() noexcept
{
  if(matrix_peak)
    kernels::Memory_Pool::instance().stop_tracking();
  try
    {
      if(verbosity >= Verbosity::debug)
        print_max_mem_used();
    }
  catch(...)
    {
      // destructors should never throw exceptions
    }
}

void Timers::start_tracking_matrix_memory(const Environment &env)
{
  auto &pool = kernels::Memory_Pool::instance();
  const size_t initial
    = mpi::AllReduce(pool.bytes_in_use(), mpi::SUM, env.comm_shared_mem);
  matrix_peak = Matrix_Memory_Peak{initial, env.node_index(), prefix};
  pool.start_tracking(env.matrix_memory_counter(initial), initial);
}

// Workers update only the number. Read it before every change of timer,
// while the prefix still names the interval in which the peak was reached.
void Timers::record_matrix_peak()
{
  if(!matrix_peak)
    return;
  const size_t bytes = kernels::Memory_Pool::instance().peak_bytes();
  if(bytes > matrix_peak->bytes)
    {
      matrix_peak->bytes = bytes;
      matrix_peak->timer = prefix;
    }
}

Matrix_Memory_Peak Timers::matrix_memory_peak()
{
  record_matrix_peak();
  auto result = matrix_peak.value();
  result.bytes = mpi::AllReduce(result.bytes, mpi::MAX);
  const int owner = mpi::AllReduce(
    result.bytes == matrix_peak->bytes ? mpi::Rank() : mpi::Size(), mpi::MIN);
  mpi::Broadcast(result.node, owner);
  mpi::Broadcast(result.timer, owner);
  if(!result.timer.empty())
    result.timer.pop_back(); // trailing '.' of the prefix
  return result;
}

Timers::Named_Timers::iterator Timers::add_and_start(const std::string &name)
{
  record_matrix_peak();
  std::string full_name = prefix + name;
  // Leave room for the trailing dot so that stop() cannot allocate.
  if(matrix_peak)
    matrix_peak->timer.reserve(full_name.size() + 1);

  process_meminfo(full_name);

  return named_timers.emplace(named_timers.end(), full_name, Timer());
}
void Timers::write_profile(const std::filesystem::path &path) const
{
  if(path.has_parent_path())
    make_directories(path.parent_path());
  std::ofstream f(path);

  f << "{" << '\n';
  for(auto it(named_timers.begin()); it != named_timers.end();)
    {
      f << "    {\"" << it->first << "\", " << it->second << "}";
      ++it;
      if(it != named_timers.end())
        {
          f << ",";
        }
      f << '\n';
    }
  f << "}" << '\n';

  SDPB_ASSERT(f.good(), "Error when writing to: ", path);
}
void Timers::print_max_mem_used() const
{
  if(max_mem_used > 0 && !max_mem_used_name.empty())
    {
      Output(node_debug_prefix, "max MemUsed: ", to_GiB(max_mem_used),
             " GiB at \"", max_mem_used_name, "\"");
    }
}

// For --verbosity=trace:
// Print memory usage for the current node (from the first rank).
// If we cannot parse /proc/meminfo, then simply print timer name.
//
// In addition, for --verbosity=debug we update max MemUsed (will be printed in the end).
void Timers::process_meminfo(const std::string &name)
{
  // Do not collect memory info for lower verbosity levels, it will not be used
  if(verbosity < Verbosity::debug)
    return;

  const auto prefix = BuildString(node_debug_prefix, "start ", name, " ");
  if(!can_read_meminfo)
    {
      // Print "start timer" without MemUsed
      if(verbosity >= Verbosity::trace)
        Output(prefix);
      return;
    }

  // Read /proc/meminfo
  constexpr bool print_error_msg = true;
  const auto meminfo
    = Proc_Meminfo::try_read(can_read_meminfo, print_error_msg);

  // Update max MemUsed info, it will be printed for --verbosity=debug
  if(meminfo.mem_used() > max_mem_used)
    {
      max_mem_used = meminfo.mem_used();
      max_mem_used_name = name;
    }

  // Print "start timer", only for --verbosity=trace
  if(verbosity < Verbosity::trace)
    return;

  // MemTotal is constant, thus we print it only once, when adding first timer
  if(named_timers.empty())
    {
      Output(prefix, "--- MemTotal: ", to_GiB(meminfo.mem_total), " GiB");
    }

  //Print MemUsed each time
  Output(prefix, "--- MemUsed: ", to_GiB(meminfo.mem_used()), " GiB");
}
}
