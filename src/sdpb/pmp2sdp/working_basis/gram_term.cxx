#include "gram_term.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <algorithm>
#include <climits>

namespace Sdpb
{
void add_gram_term(const Cholesky_Factor &factor, const BigFloat &weight,
                   Matrix &P, Matrix &sum)
{
  factor.lower_triangular_solve(P);
  Trrk(UpperOrLower::UPPER, Orientation::TRANSPOSE, Orientation::NORMAL,
       weight, P, P, 1, sum);
}

// The same Gram precision on every rank. Pack just the upper triangle.
void add_contribution(const int sender, const int owner,
                      const std::vector<size_t> &support,
                      const std::vector<size_t> &positions, const Matrix &sum,
                      Matrix &G)
{
  const int rank = mpi::Rank();
  if(rank != sender && rank != owner)
    return;
  const size_t n = support.size();
  const size_t stride = BigFloat().SerializedSize();
  std::vector<byte> packed;
  if(sender != owner)
    {
      packed.resize(n * (n + 1) / 2 * stride);
      if(rank == sender)
        parallel_for(n, [&](const size_t j) {
          auto *next = packed.data() + j * (j + 1) / 2 * stride;
          BigFloat x;
          for(size_t i = 0; i <= j; ++i)
            {
              sum.Get(i, j, x);
              next = x.Serialize(next);
            }
        });
      size_t offset = 0;
      while(offset < packed.size())
        {
          const int count = std::min<size_t>(INT_MAX, packed.size() - offset);
          if(rank == sender)
            MPI_Send(packed.data() + offset, count, MPI_BYTE, owner, 0,
                     MPI_COMM_WORLD);
          else
            MPI_Recv(packed.data() + offset, count, MPI_BYTE, sender, 0,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
          offset += count;
        }
    }
  if(rank != owner)
    return;
  parallel_for(n, [&](const size_t j) {
    const auto b = positions[support[j]];
    BigFloat x, y;
    for(size_t i = 0; i <= j; ++i)
      {
        const auto a = positions[support[i]];
        if(sender == owner)
          sum.Get(i, j, x);
        else
          x.Deserialize(packed.data() + (j * (j + 1) / 2 + i) * stride);
        G.Get(a, b, y);
        y += x;
        G.Set(a, b, y);
        if(a != b)
          G.Set(b, a, y);
      }
  });
}
}
