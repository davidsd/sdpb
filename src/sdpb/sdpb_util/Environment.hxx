#pragma once

#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"

#include <atomic>
#include <csignal>
#include <optional>

namespace Sdpb
{
// What SIGTERM does to the program while an Environment exists
enum class Sigterm_Handling
{
  // Environment doesn't change it: by default, the program ends
  none,
  // The signal only sets a flag (sigterm_received()). The solver looks at it
  // in each iteration, and stops with SIGTERM_Received.
  stop_solver
};

struct Environment
{
  // Shared memory communicator.
  // Contains all ranks for a given node.
  mpi::Comm comm_shared_mem;

  // Collective. Create and destroy on the initializing thread, a second one
  // only inside the lifetime of the first. An existing MPI session stays with
  // its caller and must provide MPI_THREAD_SERIALIZED or higher. Without an
  // existing session this object starts and finalizes MPI.
  //
  // From now on, the memory of this process is spread over the memory
  // controllers of its processors, since all threads work on the same
  // matrices. Threads started before keep the system's placement: create the
  // Environment first.
  Environment();
  Environment(int argc, char **argv,
              Sigterm_Handling sigterm_handling = Sigterm_Handling::none);
  // Restores the earlier handler of SIGTERM
  ~Environment();

  // Set precision for BigFloat (GMP) and Boost_Float (MPFR).
  // Set before creating the numbers for a solve.
  static void set_precision(mp_bitcnt_t digits2);
  // The argument of set_precision(), or nullopt before it is called
  static std::optional<mp_bitcnt_t> precision();

  // Total number of nodes
  [[nodiscard]] int num_nodes() const;
  // Node index for current rank, 0..(num_nodes-1)
  [[nodiscard]] int node_index() const;
  // The number of threads that this process should use: its share of the
  // processors of its node
  [[nodiscard]] int num_threads() const;

  // Memory available on a node at the initialization (in bytes). If the job has
  // a memory limit of its own, this and the total are what the job may use.
  [[nodiscard]] size_t initial_node_mem_available() const;
  // Memory used on a node at the initialization (in bytes)
  [[nodiscard]] size_t initial_node_mem_used() const;

  // Total Memory on a node(in bytes)
  [[nodiscard]] size_t node_mem_total() const;

  // Collective on the node. A shared counter for live matrix bytes, reset
  // between solves. Its storage lives as long as this environment.
  std::atomic<size_t> &matrix_memory_counter(size_t initial_bytes) const;

  // Since the outermost Environment with stop_solver was created.
  // Always false with Sigterm_Handling::none.
  [[nodiscard]] bool sigterm_received() const;

private:
  // Destroy after the last collective.
  struct MPI_Session
  {
    MPI_Session(int &argc, char **&argv);
    ~MPI_Session();
    MPI_Session(const MPI_Session &) = delete;
    MPI_Session &operator=(const MPI_Session &) = delete;
    bool owns_mpi = false;
  };
  MPI_Session mpi;
  mutable std::atomic<size_t> local_matrix_bytes = 0;
  mutable MPI_Win matrix_memory_window = MPI_WIN_NULL;
  mutable std::atomic<size_t> *matrix_bytes = nullptr;
  size_t _initial_node_mem_used = 0;
  size_t _node_mem_total = 0;
  int _num_nodes = -1;
  int _node_index = -1;
  int _num_threads = -1;
  // What SIGTERM did before stop_solver replaced it
  std::optional<struct sigaction> _previous_sigterm_action;

  void initialize();
  void finalize();
};
}
