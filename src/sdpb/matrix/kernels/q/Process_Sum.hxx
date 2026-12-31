#pragma once

#include "sdpb/matrix/kernels/Fixed_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi_count.hxx"

#include <mpi.h>

#include <cstddef>
#include <type_traits>

namespace Sdpb::kernels
{
// Sum a vector of inline numbers across processes. Reduction order can
// affect the last bits, so compute the sum once and broadcast that value.
template <int L> class Process_Sum
{
  using Number = kernels::Fixed_Float<L>;
  static_assert(std::is_trivially_copyable_v<Number>);
  MPI_Datatype type;
  MPI_Op operation;

  static void add(void *from, void *to, int *count, MPI_Datatype *) noexcept
  {
    const auto *a = static_cast<const Number *>(from);
    auto *b = static_cast<Number *>(to);
    for(int i = 0; i < *count; ++i)
      b[i] = b[i] + a[i];
  }

public:
  Process_Sum()
  {
    MPI_Type_contiguous(sizeof(Number), MPI_BYTE, &type);
    MPI_Type_commit(&type);
    MPI_Op_create(add, 1, &operation);
  }
  ~Process_Sum()
  {
    MPI_Op_free(&operation);
    MPI_Type_free(&type);
  }
  Process_Sum(const Process_Sum &) = delete;
  Process_Sum &operator=(const Process_Sum &) = delete;
  Process_Sum(Process_Sum &&) = delete;
  Process_Sum &operator=(Process_Sum &&) = delete;

  // Collective. Overwrite the local contribution with the same sum everywhere.
  void sum(MPI_Comm comm, Number *x, const size_t size) const
  {
    int ranks, rank;
    MPI_Comm_size(comm, &ranks);
    if(ranks == 1)
      return;
    MPI_Comm_rank(comm, &rank);
    const int count = mpi_count(size);
    MPI_Reduce(rank == 0 ? MPI_IN_PLACE : x, x, count, type, operation, 0,
               comm);
    MPI_Bcast(x, count, type, 0, comm);
  }
};
}
