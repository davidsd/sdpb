#include "sdpb/matrix/kernels/q/Q_System.hxx"

#include "sdpb/matrix/kernels/q/Stacked_Blocks.hxx"
#include "sdpb/matrix/kernels/random_entry.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <atomic>
#include <climits>
#include <cmath>
#include <random>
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
  // Check the least provisioned process before any enters the task loop.
  if(layout.num_ranks > 1)
    {
      int level;
      MPI_Query_thread(&level);
      int ready = level >= MPI_THREAD_SERIALIZED && num_threads() >= 2;
      MPI_Allreduce(MPI_IN_PLACE, &ready, 1, MPI_INT, MPI_MIN, parent);
      SDPB_ASSERT(ready, "Q on several processes needs MPI_THREAD_SERIALIZED "
                         "and at least two threads per process");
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

template <int L>
void Q_System<L>::syrk(const std::vector<P_Block<L>> &blocks,
                       const int num_bits)
{
  clear();
  set_num_bits(num_bits);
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

template <int L>
void Q_System<L>::syrk_by_columns(const int local_blocks, const int width,
                                  const Read_Piece &read, const int num_bits)
{
  clear();
  set_num_bits(num_bits);
  const int N = layout.order;
  // At least one, so that without any block Q is zero
  int rounds = std::max(1, local_blocks);
  MPI_Allreduce(MPI_IN_PLACE, &rounds, 1, MPI_INT, MPI_MAX, communicator);

  // A local generator can throw, including from a worker thread. No rank
  // can enter the scale reduction or a Gram queue until all have succeeded.
  const auto read_on_all_processes = [&](const auto &action) {
    rethrow_on_all_processes("Forming P", action, communicator);
  };
  // One global scale per column is needed before the first Gram
  // product. Visit pieces in reverse order so that the first Gram
  // product can use the piece still in the reader's buffer. The sums
  // of squared norms use fixed point, so their order is immaterial.
  std::vector<P_Block<L>> block;
  {
    std::vector<Column_Norm> columns;
    read_on_all_processes([&] {
      for(int b = local_blocks - 1; b >= 0; --b)
        for(int64_t i = (N - 1) / width * width; i >= 0; i -= width)
          {
            block.clear();
            block.push_back(read(b, int(i), std::nullopt));
            append_norms(block, columns);
          }
    });
    scale_columns(columns, exponents, communicator);
  }
  auto Q = std::make_unique<Tile_Cholesky<L>>(layout, basis, communicator);
  using Update = typename Gram_Matrix<L>::Update;
  auto update = Update::initialize;
  // Each diagonal range contributes its own Gram product. Each pair
  // contributes only its cross term. Empty processes still receive tiles.
  for(int b = 0; b < rounds; ++b)
    for(int64_t i = 0; i < N; i += width)
      for(int64_t j = i; j < N; j += width)
        {
          const std::optional<int> split
            = i == j ? std::nullopt : std::optional<int>(j);
          read_on_all_processes([&] {
            if(b == 0 && i == 0 && j == 0)
              return;
            block.clear();
            if(b < local_blocks)
              block.push_back(read(b, int(i), split));
          });
          Gram_Matrix<L> gram(layout, basis, communicator, block, exponents,
                              split);
          gram.compute(Q->matrix(), update);
          update = Update::accumulate;
        }
  unfactored_Q = std::move(Q);
}

template <int L>
bool Q_System<L>::set_upper(const int width, const Read_Upper &read,
                            const int num_bits)
{
  clear();
  set_num_bits(num_bits);
  const int N = layout.order;
  SDPB_ASSERT(width > 0 && (width == N || width % layout.tile_size == 0),
              SDPB_DEBUG_STRING(width), SDPB_DEBUG_STRING(N));
  // Scaled entries become integers in units of 2^-W, W = num_bits. Those
  // of a product of two scaled P are in units of 2^(-2 W).
  const int num_primes = basis.num_primes;
  std::vector<double> unit(num_primes, 1); // 2^W modulo each prime
  for(int p = 0; p < num_primes; ++p)
    for(int left = basis.num_bits; left > 0; left -= digit_bits)
      {
        unit[p] = std::ldexp(unit[p], std::min(left, digit_bits));
        reduce(basis, p, 1, &unit[p]);
      }
  auto Q = std::make_unique<Tile_Cholesky<L>>(layout, basis, communicator);
  // Scales come from the diagonal. From left to right, every row
  // scale needed by this range is known by the time we convert it.
  for(int first = 0; first < N;)
    {
      const int count = std::min(width, N - first);
      Array_View<Fixed_Float<L>> columns;
      rethrow_on_all_processes(
        "Forming Q",
        [&] {
          columns = read(first, count);
          SDPB_ASSERT_EQUAL(columns.width, size_t(count));
          SDPB_ASSERT_EQUAL(columns.height, size_t(first + count));
        },
        communicator);
      if(!set_upper_range(*Q, first, columns, unit))
        return false;
      first += count;
    }
  unfactored_Q = std::move(Q);
  return true;
}

template <int L>
bool Q_System<L>::set_upper_range(Tile_Cholesky<L> &Q, const int first,
                                  const Array_View<Fixed_Float<L>> &local_Q,
                                  const std::vector<double> &unit)
{
  const int end = first + int(local_Q.width);
  const int num_primes = basis.num_primes;
  // Column by column, since what is below the diagonal may be anything
  for(int j = first; j < end; ++j)
    process_sum.sum(communicator, local_Q.column(j - first), size_t(j) + 1);
  for(int j = first; j < end; ++j)
    {
      const auto &Q_jj = local_Q(j, j - first);
      if(Q_jj.is_zero() || Q_jj.sign)
        return false;
      // Q_jj < 2^e
      const int e = Q_jj.exponent;
      exponents[j] = half_rounded_up(e);
    }
  std::vector<std::pair<int, int>> tiles; // the local ones
  for(int j = first / layout.tile_size; layout.begin(j) < end; ++j)
    for(int i = 0; i <= j; ++i)
      if(layout.is_local(i, j))
        tiles.push_back({i, j});
  std::atomic<bool> bounded{true};
  parallel_for(tiles.size(), [&](const size_t t) {
    const auto [i, j] = tiles[t];
    const size_t height = layout.size(i), width = layout.size(j);
    Array<double> residues(height * width, num_primes);
    std::vector<Fixed_Float<L>> column(height);
    for(size_t c = 0; c < width; ++c)
      {
        const size_t k = layout.begin(j) + c;
        for(size_t r = 0; r < height; ++r)
          {
            const size_t l = layout.begin(i) + r;
            column[r]
              = l <= k ? kernels::ldexp(local_Q(l, k - first), -exponents[l])
                       : Fixed_Float<L>();
            // Scaled entries of a positive definite Q are below 1
            if(!column[r].is_zero() && column[r].exponent > exponents[k])
              {
                bounded = false;
                return;
              }
          }
        to_residues(basis, 0, num_primes, column.data(), height, exponents[k],
                    residues.data() + height * c, residues.height());
      }
    auto &tile = Q.matrix()[layout.index(i, j)];
    tile = Residue_Tile(height * width, num_primes);
    for(int p = 0; p < num_primes; ++p)
      {
        double *x = residues.column(p);
        for(size_t e = 0; e < residues.height(); ++e)
          x[e] *= unit[p];
        reduce(basis, p, residues.height(), x);
        std::copy_n(x, residues.height(), tile.column(p));
      }
  });
  int all_bounded = bounded;
  MPI_Allreduce(MPI_IN_PLACE, &all_bounded, 1, MPI_INT, MPI_MIN, communicator);
  return all_bounded;
}

template <int L> bool Q_System<L>::cholesky()
{
  SDPB_ASSERT(unfactored_Q, "Q must be formed before it is factored");
  ++factorizations;
  auto Q = std::move(unfactored_Q);
  if(!Q->factor())
    return false;
  factored_Q = std::move(Q);
  return true;
}

template <int L>
Fixed_Float<L> Q_System<L>::solve(const Array_View<Fixed_Float<L>> &rhs) const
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
  // With Q = D R^T R D, each column now holds R D times the solution.
  // Each entry is nonzero only on its owner. Sum squares here, since
  // the dot product of the right-hand side and solution can cancel.
  Fixed_Float<L> squared;
  for(size_t c = 0; c < rhs.width; ++c)
    squared = add_strided_dot<L>(squared, x.column(c), 1, x.column(c), 1,
                                 layout.order);
  process_sum.sum(communicator, &squared, 1);
  triangular_solve(Orientation::NORMAL, x.view());
  process_sum.sum(communicator, x.data(), x.size());
  for(size_t c = 0; c < rhs.width; ++c)
    for(size_t j = 0; j < N; ++j)
      rhs(j, c) = kernels::ldexp(x(j, c), -exponents[j]);
  return squared;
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

template <int L> void Q_System<L>::set_num_bits(const int num_bits)
{
  SDPB_ASSERT(num_bits >= digit_bits && num_bits <= max_bits,
              SDPB_DEBUG_STRING(num_bits));
  // Tile_Cholesky refers to the basis
  SDPB_ASSERT(!unfactored_Q && !factored_Q);
  if(num_bits != basis.num_bits)
    basis = Residue_Basis(num_bits, 0);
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

template <int L> int Q_System<L>::lost_bits() const
{
  SDPB_ASSERT(factored_Q, "Q must be factored first");
  // For scaled Q = R^T R, ||R^-T v||^2 = v^T Q^-1 v. Even a
  // small eigenvalue missed by every pivot contributes to this estimate.
  // Use three independent columns to reduce the chance that all three
  // nearly miss its eigenvector. Draw the same numbers on every process.
  constexpr int probes = 3;
  std::mt19937_64 random(factorizations);
  Array<Fixed_Float<L>> x(layout.order, probes);
  for(size_t j = 0; j < x.size(); ++j)
    x.data()[j] = from_double<L>(random_entry(random));
  triangular_solve(Orientation::TRANSPOSE, x.view());
  // Each entry remains only on the process that solved for it.
  process_sum.sum(communicator, x.data(), x.size());
  int loss = 0;
  for(int j = 0; j < probes; ++j)
    {
      const auto *z = x.column(j);
      const auto squared = strided_dot<L>(z, 1, z, 1, layout.order);
      loss = std::max(loss, int(squared.exponent));
    }
  return loss;
}

// CMakeLists.txt compiles this file once for each width
template class Q_System<SDPB_WORDS_COMPILED>;
}
