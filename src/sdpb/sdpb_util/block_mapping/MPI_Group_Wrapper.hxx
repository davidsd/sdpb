#pragma once

#include <El.hpp>

namespace Sdpb
{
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

inline void swap(MPI_Group_Wrapper &a, MPI_Group_Wrapper &b) noexcept
{
  using std::swap;
  swap(a.value, b.value);
}
}
