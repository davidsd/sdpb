#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"
#include "Environment.hxx"

#include "Boost_Float.hxx"
#include "Cgroup_Memory.hxx"
#include "Proc_Meminfo.hxx"
#include "assert.hxx"
#include "share_processors.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"
#include "sdpb/matrix/kernels/numa.hxx"

#include <algorithm>
#include <atomic>
#include <csignal>
#include <new>

namespace Sdpb
{
namespace
{
// SIGTERM can arrive on any thread of the process. Only lock-free
// atomic operations are safe in its signal handler.
static_assert(std::atomic<bool>::is_always_lock_free);
std::atomic<bool> sigterm_flag{false};
std::optional<mp_bitcnt_t> precision_set;

void handle_sigterm(int) noexcept
{
  sigterm_flag = true;
}
}

Environment::MPI_Session::MPI_Session(int &argc, char **&argv)
{
  int finalized, initialized;
  MPI_Finalized(&finalized);
  SDPB_ASSERT(!finalized, "Creating an SDPB environment after MPI_Finalize");
  MPI_Initialized(&initialized);
  // The thread exchanging Q tiles need not be the initializing thread.
  constexpr int required = MPI_THREAD_SERIALIZED;
  int provided;
  if(initialized)
    MPI_Query_thread(&provided);
  else
    {
      const int status = MPI_Init_thread(&argc, &argv, required, &provided);
      SDPB_ASSERT_EQUAL(status, MPI_SUCCESS);
      owns_mpi = true;
    }
  if(provided < required)
    {
      if(owns_mpi)
        MPI_Finalize();
      SDPB_RUNTIME_ERROR(
        "SDPB needs MPI_Init_thread with MPI_THREAD_SERIALIZED",
        " or higher, got thread level ", provided);
    }
}

Environment::MPI_Session::~MPI_Session()
{
  if(owns_mpi)
    {
      kernels::wait_for_workers();
      MPI_Finalize();
    }
}

Environment::Environment() : Environment(0, nullptr) {}
Environment::Environment(int argc, char **argv,
                         const Sigterm_Handling sigterm_handling)
    : mpi(argc, argv)
{
  initialize();
  if(sigterm_handling == Sigterm_Handling::stop_solver)
    {
      // As std::signal(), which can't restore the flags and the mask of the
      // previous handler
      struct sigaction action = {};
      struct sigaction previous = {};
      action.sa_handler = handle_sigterm;
      action.sa_flags = SA_RESTART;
      sigemptyset(&action.sa_mask);
      SDPB_ASSERT(sigaction(SIGTERM, &action, &previous) == 0,
                  "Cannot set a handler for SIGTERM");
      _previous_sigterm_action = previous;
    }
}
Environment::~Environment()
{
  finalize();
  if(_previous_sigterm_action.has_value())
    {
      const auto &previous = _previous_sigterm_action.value();
      sigaction(SIGTERM, &previous, nullptr);
      // An outer Environment that stops the solver still needs the flag
      if(previous.sa_handler != handle_sigterm)
        sigterm_flag = false;
    }
}
void Environment::set_precision(const mp_bitcnt_t digits2)
{
  gmp::SetPrecision(digits2);
  // gmp wants base-2 bits, but boost::multiprecision wants
  // base-10 digits.
  const unsigned digits10 = gmp::Precision() * log(2) / log(10);
  // The global default, for threads that have not used Boost_Float yet,
  // and the calling thread's own, in case it has (Boost >= 1.77)
  Boost_Float::default_precision(digits10);
  set_boost_float_thread_default_digits10(digits10);
  precision_set = digits2;
}
std::optional<mp_bitcnt_t> Environment::precision()
{
  return precision_set;
}
int Environment::num_nodes() const
{
  return _num_nodes;
}
int Environment::node_index() const
{
  return _node_index;
}
int Environment::num_threads() const
{
  return _num_threads;
}
size_t Environment::initial_node_mem_available() const
{
  return _node_mem_total - _initial_node_mem_used;
}
size_t Environment::initial_node_mem_used() const
{
  return _initial_node_mem_used;
}
size_t Environment::node_mem_total() const
{
  return _node_mem_total;
}

bool Environment::sigterm_received() const
{
  return _previous_sigterm_action.has_value() && sigterm_flag;
}

void Environment::initialize()
{
  kernels::interleave_memory();

  // Create shared memory communicator (all ranks on a node)
  MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL,
                      &comm_shared_mem.comm);

  // Determine node_index and num_nodes
  {
    int curr_node = 0;
    for(int curr_rank = 0; curr_rank < mpi::Size(); ++curr_rank)
      {
        // When we are on the first rank of the node, set node_id
        if(curr_rank == mpi::Rank() && comm_shared_mem.Rank() == 0)
          {
            _node_index = curr_node;
            curr_node++;
          }
        // All ranks on a node have the same node_index
        mpi::Broadcast(_node_index, 0, comm_shared_mem);
        mpi::Broadcast(curr_node, curr_rank, mpi::COMM_WORLD);
      }
    _num_nodes = curr_node;

    SDPB_ASSERT(_node_index >= 0, SDPB_DEBUG_STRING(_node_index));
    SDPB_ASSERT(_node_index < _num_nodes, SDPB_DEBUG_STRING(_node_index),
                SDPB_DEBUG_STRING(_num_nodes));
  }

  _num_threads = share_node_processors(comm_shared_mem);

  // Initial MemUsed (at SDPB start)
  {
    // Just to make sure that all processes performed initial allocations etc.
    // Probably it's not important.
    mpi::Barrier(comm_shared_mem);
    if(comm_shared_mem.Rank() == 0)
      {
        bool res;
        const auto meminfo = Proc_Meminfo::try_read(res);
        size_t available = res ? meminfo.mem_available : 0;
        _node_mem_total = res ? meminfo.mem_total : 0;
        // A job can have less than the node, and other jobs can use the rest
        if(const auto job = Cgroup_Memory::read(); job.has_value())
          {
            available = std::min(available, job->available);
            _node_mem_total = std::min(_node_mem_total, job->limit);
          }
        _initial_node_mem_used = _node_mem_total - available;
      }
    mpi::Broadcast(_initial_node_mem_used, 0, comm_shared_mem);
    mpi::Broadcast(_node_mem_total, 0, comm_shared_mem);
  }
}
std::atomic<size_t> &
Environment::matrix_memory_counter(const size_t initial_bytes) const
{
  if(comm_shared_mem.Size() == 1)
    {
      local_matrix_bytes = initial_bytes;
      return local_matrix_bytes;
    }
  // A lock-based atomic could use different locks in different processes.
  using Counter = std::atomic<size_t>;
  static_assert(Counter::is_always_lock_free);
  const bool first = comm_shared_mem.Rank() == 0;
  if(matrix_memory_window == MPI_WIN_NULL)
    {
      MPI_Aint bytes = first ? sizeof(Counter) : 0;
      int unit = sizeof(Counter);
      void *address;
      MPI_Win_allocate_shared(bytes, unit, MPI_INFO_NULL, comm_shared_mem.comm,
                              &address, &matrix_memory_window);
      MPI_Win_shared_query(matrix_memory_window, 0, &bytes, &unit, &address);
      matrix_bytes = static_cast<Counter *>(address);
      if(first)
        new(address) Counter(initial_bytes);
    }
  else if(first)
    *matrix_bytes = initial_bytes;
  mpi::Barrier(comm_shared_mem);
  return *matrix_bytes;
}

void Environment::finalize()
{
  _node_index = -1;
  _num_nodes = -1;
  if(matrix_memory_window != MPI_WIN_NULL)
    MPI_Win_free(&matrix_memory_window);
  mpi::Free(comm_shared_mem);
}
}
