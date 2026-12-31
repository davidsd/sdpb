#pragma once

#include "assert.hxx"

#include <climits>
#include <cstddef>

namespace Sdpb
{
// MPI counts elements with an int, also when the element is a byte
inline int mpi_count(const size_t count)
{
  SDPB_ASSERT(count <= INT_MAX, "MPI can't count to ", count);
  return int(count);
}
}
