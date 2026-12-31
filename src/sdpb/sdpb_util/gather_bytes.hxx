#pragma once

#include "mpi.hxx"

#include <vector>

// Bytes that every rank has, of any size, in the order of the ranks. Both are
// collective. MPI counts them in an int: all of them together must be below
// 2 GiB.

namespace Sdpb
{
// On rank 0. Empty on the others
[[nodiscard]] std::vector<char>
gather_bytes(const std::vector<char> &local, mpi::Comm comm);

// On every rank
[[nodiscard]] std::vector<char>
all_gather_bytes(const std::vector<char> &local, mpi::Comm comm);
}
