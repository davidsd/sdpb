#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi_count.hxx"
#include <mpi.h>

#include <string>
#include <vector>

namespace Sdpb::mpi
{
// A borrowed communicator. Only the owner of a new communicator
// (e.g. Environment) calls Free. Call MPI from one thread at a time.
struct Comm
{
  MPI_Comm comm = MPI_COMM_NULL;
  Comm() = default;
  Comm(MPI_Comm value) : comm(value) {}
  [[nodiscard]] int Rank() const
  {
    int rank;
    MPI_Comm_rank(comm, &rank);
    return rank;
  }
  [[nodiscard]] int Size() const
  {
    int size;
    MPI_Comm_size(comm, &size);
    return size;
  }
  friend bool operator==(Comm a, Comm b) { return a.comm == b.comm; }
  friend bool operator!=(Comm a, Comm b) { return !(a == b); }
};
inline const Comm COMM_WORLD(MPI_COMM_WORLD),
  COMM_SELF(MPI_COMM_SELF), COMM_NULL;
struct Group
{
  MPI_Group group = MPI_GROUP_NULL;
};
inline void Free(Group &group)
{
  MPI_Group_free(&group.group);
}
inline int Rank(Comm comm = COMM_WORLD)
{
  return comm.Rank();
}
inline int Size(Comm comm = COMM_WORLD)
{
  return comm.Size();
}
inline void Free(Comm &comm)
{
  MPI_Comm_free(&comm.comm);
}
inline void Barrier(Comm comm = COMM_WORLD)
{
  MPI_Barrier(comm.comm);
}
inline void Abort(Comm comm, int error)
{
  MPI_Abort(comm.comm, error);
}

inline const MPI_Op SUM = MPI_SUM, MIN = MPI_MIN, MAX = MPI_MAX,
                    LOGICAL_OR = MPI_LOR;

namespace detail
{
// Reject promotions: the MPI type must match the actual buffer.
template <class T> MPI_Datatype datatype(T) = delete;
inline MPI_Datatype datatype(bool)
{
  return MPI_C_BOOL;
}
inline MPI_Datatype datatype(int)
{
  return MPI_INT;
}
inline MPI_Datatype datatype(unsigned)
{
  return MPI_UNSIGNED;
}
inline MPI_Datatype datatype(long)
{
  return MPI_LONG;
}
inline MPI_Datatype datatype(unsigned long)
{
  return MPI_UNSIGNED_LONG;
}
inline MPI_Datatype datatype(long long)
{
  return MPI_LONG_LONG_INT;
}
inline MPI_Datatype datatype(unsigned long long)
{
  return MPI_UNSIGNED_LONG_LONG;
}
inline MPI_Datatype datatype(double)
{
  return MPI_DOUBLE;
}
inline MPI_Datatype datatype(byte)
{
  return MPI_UNSIGNED_CHAR;
}
inline MPI_Datatype datatype(char)
{
  return MPI_CHAR;
}
}
template <class T>
void Broadcast(T *values, size_t n, int root, Comm comm = COMM_WORLD)
{
  MPI_Bcast(values, mpi_count(n), detail::datatype(T{}), root, comm.comm);
}
template <class T> void Broadcast(T &x, int root, Comm comm = COMM_WORLD)
{
  Broadcast(&x, 1, root, comm);
}
inline void Broadcast(BigFloat &x, int root, Comm comm = COMM_WORLD)
{
  std::vector<byte> data(x.SerializedSize());
  if(Rank(comm) == root)
    x.Serialize(data.data());
  Broadcast(data.data(), data.size(), root, comm);
  if(Rank(comm) != root)
    x.Deserialize(data.data());
}
inline void Broadcast(std::string &text, int root, Comm comm = COMM_WORLD)
{
  size_t size = text.size();
  Broadcast(size, root, comm);
  text.resize(size);
  Broadcast(text.data(), size, root, comm);
}
// In-place reductions of arrays of MPI scalars. Reduce leaves the sum,
// minimum or maximum on root alone.
template <class T>
void AllReduce(T *values, size_t count, MPI_Op op, Comm comm = COMM_WORLD)
{
  MPI_Allreduce(MPI_IN_PLACE, values, mpi_count(count), detail::datatype(T{}),
                op, comm.comm);
}
template <class T>
void Reduce(T *values, size_t count, MPI_Op op, int root,
            Comm comm = COMM_WORLD)
{
  MPI_Reduce(Rank(comm) == root ? MPI_IN_PLACE : values, values,
             mpi_count(count), detail::datatype(T{}), op, root, comm.comm);
}
template <class T> T AllReduce(T value, MPI_Op op, Comm comm = COMM_WORLD)
{
  T result;
  MPI_Allreduce(&value, &result, 1, detail::datatype(T{}), op, comm.comm);
  return result;
}
// Only scalars, all at the same precision. Sum in rank order.
inline BigFloat
AllReduce(const BigFloat &value, MPI_Op op, Comm comm = COMM_WORLD)
{
  SDPB_ASSERT(op == SUM || op == MAX || op == MIN,
              "Invalid MPI reduction of a BigFloat");
  const int n = Size(comm);
  if(n == 1)
    return value;
  const int bytes = mpi_count(value.SerializedSize());
  std::vector<byte> data(size_t(n) * bytes);
  value.Serialize(data.data() + size_t(Rank(comm)) * bytes);
  MPI_Allgather(MPI_IN_PLACE, 0, MPI_BYTE, data.data(), bytes, MPI_BYTE,
                comm.comm);
  BigFloat result(0, value.Precision()), x(0, value.Precision());
  auto *next = result.Deserialize(data.data());
  for(int i = 1; i < n; ++i)
    {
      next = x.Deserialize(next);
      if(op == SUM)
        result += x;
      else if((op == MAX && x > result) || (op == MIN && x < result))
        result = x;
    }
  return result;
}
template <class T> T AllReduce(const T &value, Comm comm = COMM_WORLD)
{
  return AllReduce(value, SUM, comm);
}
}
