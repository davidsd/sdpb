#pragma once

#include "sdpb/sdpb_util/mpi.hxx"

namespace Sdpb
{
// Frees the communicator in the destructor.
// Can't be copied or moved. Don't add a default move: it would copy the
// handle, and both objects would free it.
struct MPI_Comm_Wrapper
{
  mpi::Comm value;
  MPI_Comm_Wrapper() = default;
  MPI_Comm_Wrapper(const MPI_Comm_Wrapper &) = delete;
  void operator=(const MPI_Comm_Wrapper &) = delete;
  ~MPI_Comm_Wrapper()
  {
    if(value != mpi::COMM_WORLD && value != mpi::COMM_SELF
       && value != mpi::COMM_NULL)
      {
        mpi::Free(value);
      }
  }
};
}
