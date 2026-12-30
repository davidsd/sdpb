#pragma once

#include "sdpb/sdpb_util/mpi.hxx"

namespace Sdpb
{
// Frees the group in the destructor.
// Can't be copied or moved. Don't add a default move: it would copy the
// handle, and both objects would free it.
struct MPI_Group_Wrapper
{
  mpi::Group value;
  MPI_Group_Wrapper() = default;
  MPI_Group_Wrapper(const MPI_Group_Wrapper &) = delete;
  void operator=(const MPI_Group_Wrapper &) = delete;
  ~MPI_Group_Wrapper()
  {
    if(value.group != MPI_GROUP_NULL && value.group != MPI_GROUP_EMPTY)
      {
        mpi::Free(value);
      }
  }
};
}
