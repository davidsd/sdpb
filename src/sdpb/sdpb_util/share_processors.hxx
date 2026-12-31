#pragma once

#include "mpi.hxx"

#include <vector>

namespace Sdpb
{
// How many processors this process may use
int num_allowed_processors();

// How many processors the process that started this one may use, e.g. mpirun.
// Without Linux the same as num_allowed_processors().
int num_processors_of_parent();

// The number of threads for each process of a node. may_use[p][cpu] says
// whether process p may use a processor. Processes that may use the same
// processors share them evenly, and each gets at least one thread.
std::vector<int>
share_processors(const std::vector<std::vector<bool>> &may_use);

// The number of threads for this process: its share of the processors of its
// node. Collective over the node.
int share_node_processors(const mpi::Comm &node);
}
