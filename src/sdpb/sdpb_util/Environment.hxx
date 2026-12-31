#pragma once

#include <El.hpp>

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
  El::mpi::Comm comm_shared_mem;

  Environment();
  Environment(int argc, char **argv,
              Sigterm_Handling sigterm_handling = Sigterm_Handling::none);
  Environment(const Environment &) = delete;
  Environment &operator=(const Environment &) = delete;
  // Restores the earlier handler of SIGTERM
  ~Environment();

  // Set precision for El::BigFloat (GMP) and Boost_Float (MPFR).
  // Only once per process (El::gmp::SetPrecision).
  static void set_precision(mp_bitcnt_t digits2);
  // The argument of set_precision(), or nullopt before it is called
  static std::optional<mp_bitcnt_t> precision();

  // Total number of nodes
  [[nodiscard]] int num_nodes() const;
  // Node index for current rank, 0..(num_nodes-1)
  [[nodiscard]] int node_index() const;

  // If the job has a memory limit that is smaller than the node's memory, these
  // three describe the job: what it can still use, uses, and may use at most.

  // Memory available on a node at the initialization (in bytes)
  [[nodiscard]] size_t initial_node_mem_available() const;
  // Memory used on a node at the initialization (in bytes)
  [[nodiscard]] size_t initial_node_mem_used() const;
  // Total Memory on a node(in bytes). 0 if it is unknown
  [[nodiscard]] size_t node_mem_total() const;

  // Always false with Sigterm_Handling::none
  [[nodiscard]] bool sigterm_received() const;

private:
  El::Environment env;
  size_t _initial_node_mem_used = 0;
  size_t _node_mem_total = 0;
  int _num_nodes = -1;
  int _node_index = -1;
  // What SIGTERM did before stop_solver replaced it
  std::optional<struct sigaction> _previous_sigterm_action;

  void initialize();
  void finalize();
};
}
