#pragma once

#include <El.hpp>

namespace Sdpb
{
// Frees the group in the destructor.
// Can't be copied or moved. Don't add a default move: it would copy the
// handle, and both objects would free it.
struct MPI_Group_Wrapper
{
  El::mpi::Group value;
  MPI_Group_Wrapper() = default;
  MPI_Group_Wrapper(const MPI_Group_Wrapper &) = delete;
  void operator=(const MPI_Group_Wrapper &) = delete;
  ~MPI_Group_Wrapper()
  {
    if(value != El::mpi::GROUP_NULL && value != El::mpi::GROUP_EMPTY)
      {
        El::mpi::Free(value);
      }
  }
};
}
