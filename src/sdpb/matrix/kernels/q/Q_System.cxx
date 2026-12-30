#include "sdpb/matrix/kernels/q/Q_System.hxx"

#include "sdpb/matrix/kernels/q/Stacked_Blocks.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <atomic>
#include <climits>
#include <cmath>
#include <utility>

namespace Sdpb::kernels
{
namespace
{
int rank_of(MPI_Comm communicator)
{
  int rank;
  MPI_Comm_rank(communicator, &rank);
  return rank;
}
int size_of(MPI_Comm communicator)
{
  int size;
  MPI_Comm_size(communicator, &size);
  return size;
}
}

template <int L>
Q_System<L>::Q_System(MPI_Comm parent, const int order, const int tile_size)
    : layout(order, tile_size, rank_of(parent), size_of(parent)),
      basis(max_bits, 0),
      exponents(order, 0)
{
  SDPB_ASSERT(tile_size <= max_exact_terms,
              "A sum over a tile of Q is not exact");
  if(layout.num_ranks > 1)
    {
      int level;
      MPI_Query_thread(&level);
      int ready = level >= MPI_THREAD_SERIALIZED;
      MPI_Allreduce(MPI_IN_PLACE, &ready, 1, MPI_INT, MPI_MIN, parent);
      SDPB_ASSERT(ready, "Q on several processes needs MPI_THREAD_SERIALIZED");
    }
  MPI_Comm_dup(parent, &communicator);
}
template <int L> Q_System<L>::~Q_System()
{
  MPI_Comm_free(&communicator);
}

// The scales must not depend on which process has which block, since the
// factor's bits depend on them. So squared norms are added as integers, each
// rounded up.
namespace
{
struct Column_Norm
{
  int index;
  int exponent = zero_exponent;
  double square = 0;
};

// Record the squared norm in units of 2^(2 exponent). The double
// estimate only chooses the power of two. Allow for rounding below.
template <int L>
void append_norms(const std::vector<P_Block<L>> &blocks,
                  std::vector<Column_Norm> &columns)
{
  struct Position
  {
    size_t block, stored;
  };
  std::vector<Position> positions;
  for(size_t b = 0; b < blocks.size(); ++b)
    for(size_t c = 0; c < blocks[b].columns.size(); ++c)
      positions.push_back({b, c});
  const auto offset = columns.size();
  columns.resize(offset + positions.size());
  constexpr size_t columns_per_task = 16;
  // Workers write disjoint ranges of the new entries.
  parallel_for_chunks(
    positions.size(), columns_per_task,
    [&](const size_t begin, const size_t count) {
      for(size_t k = begin; k < begin + count; ++k)
        {
          const auto [b, c] = positions[k];
          auto &column = columns[offset + k];
          const auto &P = blocks[b];
          column.index = P.columns[c];
          const Fixed_Float<L> *x = P.column(c);
          const size_t first = P.first_row[c];
          for(size_t r = first; r < P.height; ++r)
            if(!x[r].is_zero())
              column.exponent = std::max(column.exponent, int(x[r].exponent));
          for(size_t r = first; r < P.height; ++r)
            if(!x[r].is_zero() && column.exponent - x[r].exponent <= 60)
              {
                const double value
                  = std::ldexp(double(x[r].mantissa[L - 1]),
                               x[r].exponent - column.exponent - 64);
                column.square += value * value;
              }
          // Even an INT_MAX-row block adds fewer than 2^31 doubles.
          // Allow more than 2^31 units of roundoff for these long columns.
          if(P.height > (1u << 20))
            column.square *= 1 + 0x1p-20;
        }
    });
}
// Collective. The upward allowance covers the rounding of the sums
// for blocks of up to 2^20 rows. Terms 60 bits down are negligible.
void scale_columns(const std::vector<Column_Norm> &columns,
                   std::vector<int> &exponents, MPI_Comm communicator)
{
  const int N = mpi_count(exponents.size());
  std::vector<int> largest(N, zero_exponent);
  for(const auto &column : columns)
    largest[column.index] = std::max(largest[column.index], column.exponent);
  MPI_Allreduce(MPI_IN_PLACE, largest.data(), N, MPI_INT, MPI_MAX,
                communicator);
  // units of 2^(2 largest - unit_bits); a sum of fewer than 2^33 squares below
  // 1 fits
  constexpr int unit_bits = 30;
  std::vector<int64_t> squares(N, 0);
  for(const auto &column : columns)
    if(column.square > 0)
      {
        const int j = column.index;
        squares[j] += int64_t(std::ceil(std::ldexp(
          column.square * (1 + 0x1p-30),
          unit_bits - 2 * std::min(largest[j] - column.exponent, 100))));
      }
  MPI_Allreduce(MPI_IN_PLACE, squares.data(), N, MPI_INT64_T, MPI_SUM,
                communicator);
  for(int j = 0; j < N; ++j)
    {
      if(squares[j] == 0)
        {
          exponents[j] = 0;
          continue;
        }
      // norm^2 < 2^(2 largest + e)
      const int e = 64 - __builtin_clzll(uint64_t(squares[j])) - unit_bits;
      exponents[j] = largest[j] + half_rounded_up(e);
    }
}
}

template <int L> void Q_System<L>::syrk(const std::vector<P_Block<L>> &blocks)
{
  clear();
  {
    std::vector<Column_Norm> columns;
    append_norms(blocks, columns);
    scale_columns(columns, exponents, communicator);
  }
  auto Q = std::make_unique<Tile_Cholesky<L>>(layout, basis, communicator);
  const Stacked_Blocks<L> stacked(blocks);
  Gram_Matrix<L>(layout, basis, communicator, stacked.blocks, exponents)
    .compute(Q->matrix());
  unfactored_Q = std::move(Q);
}

template <int L> bool Q_System<L>::cholesky()
{
  SDPB_ASSERT(unfactored_Q, "Q must be formed before it is factored");
  auto Q = std::move(unfactored_Q);
  if(!Q->factor())
    return false;
  factored_Q = std::move(Q);
  return true;
}

template <int L>
void Q_System<L>::solve(const Array_View<Fixed_Float<L>> &rhs) const
{
  SDPB_ASSERT(factored_Q, "Q must be factored first");
  SDPB_ASSERT_EQUAL(rhs.height, size_t(layout.order));
  const size_t N = layout.order;
  Array<Fixed_Float<L>> x(N, rhs.width);
  for(size_t c = 0; c < rhs.width; ++c)
    for(size_t j = 0; j < N; ++j)
      x(j, c) = kernels::ldexp(rhs(j, c), -exponents[j]);
  process_sum.sum(communicator, x.data(), x.size());
  triangular_solve(Orientation::TRANSPOSE, x.view());
  triangular_solve(Orientation::NORMAL, x.view());
  process_sum.sum(communicator, x.data(), x.size());
  for(size_t c = 0; c < rhs.width; ++c)
    for(size_t j = 0; j < N; ++j)
      rhs(j, c) = kernels::ldexp(x(j, c), -exponents[j]);
}

namespace
{
// Exchange of short pieces of vectors, in the thread that solves
template <int L> struct Vector_Exchange
{
  MPI_Comm communicator;
  std::vector<Fixed_Float<L>> buffer;

  void send(const Fixed_Float<L> *data, const size_t count, const int receiver,
            const int tag) const
  {
    MPI_Send(data, mpi_count(count * sizeof(Fixed_Float<L>)), MPI_BYTE,
             receiver, tag, communicator);
  }
  const Fixed_Float<L> *
  receive(const size_t count, const int sender, const int tag)
  {
    buffer.resize(count);
    MPI_Recv(buffer.data(), mpi_count(count * sizeof(Fixed_Float<L>)),
             MPI_BYTE, sender, tag, communicator, MPI_STATUS_IGNORE);
    return buffer.data();
  }
};
}

template <int L>
void Q_System<L>::triangular_solve(const Orientation orientation,
                                   const Array_View<Fixed_Float<L>> &x) const
{
  const bool transpose = orientation == Orientation::TRANSPOSE;
  const int T = layout.num_tiles;
  const size_t width = x.width;
  // This process's part of what the tiles solved so far subtract from the
  // others
  Array<Fixed_Float<L>> sums(layout.order, width);
  std::fill_n(sums.data(), sums.size(), Fixed_Float<L>());
  Vector_Exchange<L> exchange{communicator, {}};
  std::vector<Fixed_Float<L>> solved;
  for(int step = 0; step < T; ++step)
    {
      const int k = transpose ? step : T - 1 - step;
      const size_t n = layout.size(k), begin = layout.begin(k);
      const int owner = layout.owner(k, k);
      solved.resize(n * width);
      // The tiles of row or column k of R connect x(k) with x(l): R(k, l) if
      // l > k, R(l, k) if l < k
      const auto is_solved
        = [&](const int l) { return transpose ? l < k : l > k; };
      std::vector<bool> has_part(layout.num_ranks, false),
        needs(layout.num_ranks, false);
      // The local ones that connect x(k) with what is left to solve
      std::vector<int> tiles;
      for(int l = 0; l < T; ++l)
        if(l != k)
          {
            const int i = std::min(k, l), j = std::max(k, l);
            (is_solved(l) ? has_part : needs)[layout.owner(i, j)] = true;
            if(!is_solved(l) && layout.is_local(i, j))
              tiles.push_back(l);
          }
      if(layout.rank == owner)
        {
          for(size_t c = 0; c < width; ++c)
            for(size_t r = 0; r < n; ++r)
              solved[r + n * c] = x(begin + r, c) + sums(begin + r, c);
          for(int rank = 0; rank < layout.num_ranks; ++rank)
            if(has_part[rank] && rank != layout.rank)
              {
                const Fixed_Float<L> *part
                  = exchange.receive(n * width, rank, k);
                for(size_t e = 0; e < n * width; ++e)
                  solved[e] = solved[e] + part[e];
              }
          const auto R = factored_Q->R_tile(k, k).view().block(0, 0, n, n);
          const Array_View<Fixed_Float<L>> solution(solved.data(), n, width,
                                                    n);
          if(transpose)
            solve_transposed_tile<L>(R, factored_Q->inverse_diagonal(k),
                                     solution);
          else
            solve_tile<L>(R, factored_Q->inverse_diagonal(k), solution);
          for(int rank = 0; rank < layout.num_ranks; ++rank)
            if(needs[rank] && rank != layout.rank)
              exchange.send(solved.data(), n * width, rank, T + k);
        }
      else
        {
          if(has_part[layout.rank])
            {
              for(size_t c = 0; c < width; ++c)
                for(size_t r = 0; r < n; ++r)
                  solved[r + n * c] = sums(begin + r, c);
              exchange.send(solved.data(), n * width, owner, k);
            }
          if(needs[layout.rank])
            {
              const Fixed_Float<L> *values
                = exchange.receive(n * width, owner, T + k);
              std::copy_n(values, n * width, solved.data());
            }
        }
      for(size_t c = 0; c < width; ++c)
        for(size_t r = 0; r < n; ++r)
          x(begin + r, c)
            = layout.rank == owner ? solved[r + n * c] : Fixed_Float<L>();
      parallel_for(tiles.size(), [&](const size_t t) {
        const int l = tiles[t];
        const auto &R = factored_Q->R_tile(std::min(k, l), std::max(k, l));
        const size_t size = layout.size(l);
        for(size_t c = 0; c < width; ++c)
          for(size_t e = 0; e < size; ++e)
            {
              // minus row e of R(k, l)^T, or of R(l, k), times x(k)
              const Fixed_Float<L> *row
                = transpose ? R.column(e) : R.data() + e;
              auto &sum = sums(layout.begin(l) + e, c);
              sum = kernels::subtract_strided_dot_upper<L>(
                sum, row, transpose ? 1 : size, solved.data() + n * c, 1,
                int(n));
            }
      });
    }
}

template <int L> Fixed_Float<L> Q_System<L>::condition_number() const
{
  SDPB_ASSERT(factored_Q, "Q must be factored first");
  // Each diagonal entry has one owner. Restore its scale before comparing.
  Array<Fixed_Float<L>> diagonal(layout.order, 1);
  std::fill_n(diagonal.data(), diagonal.size(), Fixed_Float<L>());
  for(int k = 0; k < layout.num_tiles; ++k)
    if(layout.is_local(k, k))
      for(int r = 0; r < layout.size(k); ++r)
        diagonal(layout.begin(k) + r, 0) = kernels::ldexp(
          factored_Q->R_tile(k, k)(r, r), exponents[layout.begin(k) + r]);
  process_sum.sum(communicator, diagonal.data(), diagonal.size());
  Fixed_Float<L> largest = diagonal(0, 0), smallest = diagonal(0, 0);
  for(int j = 1; j < layout.order; ++j)
    {
      largest = largest < diagonal(j, 0) ? diagonal(j, 0) : largest;
      smallest = diagonal(j, 0) < smallest ? diagonal(j, 0) : smallest;
    }
  const Fixed_Float<L> ratio = largest / smallest;
  return ratio * ratio;
}

// CMakeLists.txt compiles this file once for each width
template class Q_System<SDPB_WORDS_COMPILED>;
}
