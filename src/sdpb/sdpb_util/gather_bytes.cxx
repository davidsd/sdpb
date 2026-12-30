#include "gather_bytes.hxx"

#include "mpi_count.hxx"

#include <cstddef>

namespace Sdpb
{
namespace
{
// Where each rank's bytes begin, and after the last one their total size
std::vector<int> offsets_of(const std::vector<int> &sizes)
{
  std::vector<int> offsets{0};
  for(const int size : sizes)
    offsets.push_back(mpi_count(size_t(offsets.back()) + size_t(size)));
  return offsets;
}
}

std::vector<char>
gather_bytes(const std::vector<char> &local, const mpi::Comm comm)
{
  const int size = mpi_count(local.size());
  std::vector<int> sizes(comm.Rank() == 0 ? comm.Size() : 0);
  MPI_Gather(&size, 1, MPI_INT, sizes.data(), 1, MPI_INT, 0, comm.comm);
  const auto offsets = offsets_of(sizes);
  std::vector<char> result(offsets.back());
  MPI_Gatherv(local.data(), size, MPI_CHAR, result.data(), sizes.data(),
              offsets.data(), MPI_CHAR, 0, comm.comm);
  return result;
}

std::vector<char>
all_gather_bytes(const std::vector<char> &local, const mpi::Comm comm)
{
  const int size = mpi_count(local.size());
  std::vector<int> sizes(comm.Size());
  MPI_Allgather(&size, 1, MPI_INT, sizes.data(), 1, MPI_INT, comm.comm);
  const auto offsets = offsets_of(sizes);
  std::vector<char> result(offsets.back());
  MPI_Allgatherv(local.data(), size, MPI_CHAR, result.data(), sizes.data(),
                 offsets.data(), MPI_CHAR, comm.comm);
  return result;
}
}
