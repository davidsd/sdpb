#include "Environment.hxx"

#include "Boost_Float.hxx"
#include "Cgroup_Memory.hxx"
#include "Proc_Meminfo.hxx"
#include "assert.hxx"

#include <algorithm>
#include <csignal>

namespace Sdpb
{
namespace
{
volatile std::sig_atomic_t sigterm_flag = 0;
std::optional<mp_bitcnt_t> precision_set;

void handle_sigterm(int)
{
  sigterm_flag = 1;
}
}

Environment::Environment() : Environment(0, nullptr) {}
Environment::Environment(int argc, char **argv,
                         const Sigterm_Handling sigterm_handling)
    : env(argc, argv)
{
  if(sigterm_handling == Sigterm_Handling::stop_solver)
    {
      // As std::signal(), which can't restore the flags and the mask of the
      // previous handler
      struct sigaction action{}, previous{};
      action.sa_handler = handle_sigterm;
      action.sa_flags = SA_RESTART;
      sigemptyset(&action.sa_mask);
      SDPB_ASSERT(sigaction(SIGTERM, &action, &previous) == 0,
                  "Cannot set a handler for SIGTERM");
      _previous_sigterm_action = previous;
    }
  initialize();
}
Environment::~Environment()
{
  finalize();
  if(_previous_sigterm_action.has_value())
    {
      sigaction(SIGTERM, &_previous_sigterm_action.value(), nullptr);
      sigterm_flag = 0;
    }
}
void Environment::set_precision(const mp_bitcnt_t digits2)
{
  El::gmp::SetPrecision(digits2);
  // El::gmp wants base-2 bits, but boost::multiprecision wants
  // base-10 digits.
  const unsigned digits10 = El::gmp::Precision() * log(2) / log(10);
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
  return sigterm_flag != 0;
}

void Environment::initialize()
{
  // Create shared memory communicator (all ranks on a node)
  MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL,
                      &comm_shared_mem.comm);

  // Determine node_index and num_nodes
  {
    int curr_node = 0;
    for(int curr_rank = 0; curr_rank < El::mpi::Size(); ++curr_rank)
      {
        // When we are on the first rank of the node, set node_id
        if(curr_rank == El::mpi::Rank() && comm_shared_mem.Rank() == 0)
          {
            _node_index = curr_node;
            curr_node++;
          }
        // All ranks on a node have the same node_index
        El::mpi::Broadcast(_node_index, 0, comm_shared_mem);
        El::mpi::Broadcast(curr_node, curr_rank, El::mpi::COMM_WORLD);
      }
    _num_nodes = curr_node;

    SDPB_ASSERT(_node_index >= 0, SDPB_DEBUG_STRING(_node_index));
    SDPB_ASSERT(_node_index < _num_nodes, SDPB_DEBUG_STRING(_node_index),
           SDPB_DEBUG_STRING(_num_nodes));
  }

  // Initial MemUsed (at SDPB start)
  {
    // Just to make sure that all processes performed initial allocations etc.
    // Probably it's not important.
    El::mpi::Barrier(comm_shared_mem);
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
    El::mpi::Broadcast(_initial_node_mem_used, 0, comm_shared_mem);
    El::mpi::Broadcast(_node_mem_total, 0, comm_shared_mem);
  }
}
void Environment::finalize()
{
  _node_index = -1;
  _num_nodes = -1;
  El::mpi::Free(comm_shared_mem);
}
}
