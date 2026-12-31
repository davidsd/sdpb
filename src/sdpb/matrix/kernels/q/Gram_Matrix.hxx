// The upper tiles of Q = sum over all blocks of all processes of P^T P, in
// residues.
//
// The columns are taken in ranges of whole tiles, up to max_range_width wide.
// The product of two ranges, modulo one prime, is one task: it reads the
// residues of the two ranges from memory once, which is what limits the speed
// with all threads at work, and leaves out P's zeros run by run. Its sum is
// then cut into tiles.
// If Q is so small that this makes few tasks, each is divided further, by
// ranges of blocks.
//
// The primes are taken in batches, so that P's residues never need more memory
// than P's nonzero entries themselves. Two batches are in memory: while the
// last products of one run, free threads make the residues of the next.
#pragma once

#include "sdpb/matrix/kernels/q/P_Block.hxx"
#include "sdpb/matrix/kernels/q/Message_Pump.hxx"
#include "sdpb/matrix/kernels/q/Tile_Layout.hxx"
#include "sdpb/matrix/kernels/q/unit_scale_residues.hxx"

#include "sdpb/matrix/kernels/Threads.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#if defined(__x86_64__)
#include <immintrin.h>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <thread>
#include <tuple>
#include <vector>

namespace Sdpb::kernels
{
// Balanced residues, about 2^22 at most, fit into three bytes
struct Packed_Residues
{
  static size_t bytes(const size_t count)
  {
    return (3 * count + 8 + 7) / 8 * 8;
  }
  static void pack(const float *residues, const size_t count, char *to)
  {
    for(size_t e = 0; e < count; ++e)
      {
        const int32_t r = int32_t(residues[e]);
        std::memcpy(to + 3 * e, &r,
                    4); // the next one overwrites the fourth byte
      }
  }
  static void add(const char *from, const size_t count, float *residues)
  {
    for(size_t e = 0; e < count; ++e)
      {
        int32_t r;
        std::memcpy(&r, from + 3 * e, 4);
        // A sum of two reduced residues is exact in a float too
        residues[e] += float(int32_t(uint32_t(r) << 8) >> 8);
      }
  }
};

template <int L> class Gram_Matrix
{
public:
  // Collective. column_exponents[j]: the norm of column j of all P together is
  // below 2^column_exponents[j]. With split, form only the cross product of
  // columns below split with columns from split onward. Both ranges may meet
  // in a single tile.
  Gram_Matrix(const Tile_Layout &layout, const Residue_Basis &basis,
              MPI_Comm communicator, const std::vector<P_Block<L>> &blocks,
              const std::vector<int> &column_exponents,
              std::optional<int> split = std::nullopt);

  enum class Update
  {
    initialize,
    accumulate
  };
  // Collective. tiles[layout.index(i, j)] = residues of tile (i, j), reduced,
  // for the local tiles i <= j, or are added to it (Update::accumulate).
  // The entries are divided by the powers of 2 of their row and column.
  void compute(std::vector<Residue_Tile> &tiles,
               Update update = Update::initialize);

private:
  // Wider ranges read the memory less, but a thread's sum of a task must stay
  // in its caches. Found by timing with all threads busy.
  static constexpr int max_range_width = 384;
  // Of the entries of a segment, zeros included
  static constexpr double max_share_of_zeros = 0.05;

  // Neighboring columns of one block's P, in one range, that begin at about
  // the same row
  struct Segment
  {
    size_t block;
    size_t first_stored; // position of the first one in P_Block::columns
    int first_column;    // its index in Q, from the range's first one on
    int width, first_row, rows;
    // for each prime of batch b, in residues[b % 2], a column-major matrix of
    // rows first_row .. rows - 1
    std::array<Array<float>, 2> residues;
    int height() const { return rows - first_row; }
  };
  struct Tile_Index
  {
    int i, j;
  };
  // Two ranges of columns a <= b, and the tiles that this process adds to
  struct Range_Pair
  {
    int a, b;
    std::vector<Tile_Index> tiles;
    // For batch b, in place b % 2: its products left, and the sums for tiles
    // of other processes, made when the first of them is done
    std::array<std::atomic<size_t>, 2> products_left{};
    std::mutex mutex;
    std::array<std::vector<Residue_Tile>, 2> outgoing;
  };
  // A few columns of a segment
  struct Piece
  {
    Segment *segment;
    int range, first, width;
  };
  // Consecutive primes, and what is left to do for them
  struct Batch
  {
    int first_prime, num_primes;
    // All threads change these. In one cache line they would hold each other up
    alignas(64) std::atomic<size_t> next_conversion{0};
    alignas(64) std::atomic<size_t> conversions_left{0};
    alignas(64) std::atomic<size_t> next_product{0};
    alignas(64) std::atomic<size_t> products_left{0};
  };

  const Tile_Layout layout;
  const Residue_Basis &basis;
  MPI_Comm communicator;
  const std::vector<P_Block<L>> &blocks;
  const std::vector<int> &column_exponents;
  const std::optional<int> split;
  int tiles_in_range = 1, num_ranges = 0;
  // Part r of the blocks: blocks part_begin[r] .. part_begin[r + 1] - 1
  std::vector<size_t> part_begin;
  [[nodiscard]] size_t num_parts() const { return part_begin.size() - 1; }
  // of a range, by block and then by column
  std::vector<std::vector<Segment>> segments;
  std::vector<Piece> pieces;
  // Pieces conversion_begin[c] .. conversion_begin[c + 1] - 1 are converted by
  // one task
  std::vector<size_t> conversion_begin;
  std::deque<Range_Pair> pairs;  // those with a term
  std::vector<Tile_Index> owned; // the upper tiles of this process
  // tiles_from[r]: the tiles of this process of which process r has a term, in
  // the order of r's pairs
  std::vector<std::vector<Tile_Index>> tiles_from;

  [[nodiscard]] int first_tile(const int range) const
  {
    return range * tiles_in_range;
  }
  [[nodiscard]] int end_tile(const int range) const
  {
    return std::min(layout.num_tiles, first_tile(range + 1));
  }
  [[nodiscard]] int first_column(const int range) const
  {
    return layout.begin(first_tile(range));
  }
  [[nodiscard]] int range_width(const int range) const
  {
    return std::min(layout.order, first_column(range + 1))
           - first_column(range);
  }
  void find_segments();
  void find_pairs();
  void find_parts();
  // As many primes as fit into half of the memory of the numbers themselves
  [[nodiscard]] int primes_in_batch() const
  {
    return std::min<int>(
      basis.num_primes,
      std::max<size_t>(1, sizeof(Fixed_Float<L>) / sizeof(float) / 2));
  }
  void
  set_residues(const Piece &piece, int batch, int first_prime, int num_primes);
  // sums = this process's part of the product of two ranges modulo a prime of
  // a batch, reduced from one part of the blocks
  void multiply(const Range_Pair &pair, int part, int batch,
                int prime_in_batch, int prime, double *sums) const;
  class Gram_Tasks;
  // The first segment of a range that belongs to this block or a later one
  [[nodiscard]] size_t first_segment(const int range, const size_t block) const
  {
    const auto &list = segments[range];
    return std::lower_bound(
             list.begin(), list.end(), block,
             [](const Segment &s, const size_t b) { return s.block < b; })
           - list.begin();
  }
  // body(left, right) for the pairs of segments of the same block, of blocks
  // begin .. end - 1; if a = b with left up to right
  template <class Body>
  void for_each_product(const int a, const int b, const size_t begin,
                        const size_t end, const Body &body) const
  {
    const auto &left = segments[a], &right = segments[b];
    size_t x = first_segment(a, begin);
    for(size_t y = first_segment(b, begin);
        y < right.size() && right[y].block < end; ++y)
      {
        while(x < left.size() && left[x].block < right[y].block)
          ++x;
        for(size_t l = x; l < left.size() && left[l].block == right[y].block
                          && (a != b || l <= y);
            ++l)
          if(!split
             || (first_column(a) + left[l].first_column < *split
                 && first_column(b) + right[y].first_column >= *split))
            body(left[l], right[y]);
      }
  }
  std::vector<Tile_Index> tiles_of_pair(const int a, const int b) const
  {
    std::vector<Tile_Index> result;
    for(int i = first_tile(a); i < end_tile(a); ++i)
      for(int j = std::max(i, first_tile(b)); j < end_tile(b); ++j)
        result.push_back({i, j});
    return result;
  }
  [[nodiscard]] size_t entries(const int i, const int j) const
  {
    return size_t(layout.size(i)) * layout.size(j);
  }
};

template <int L>
Gram_Matrix<L>::Gram_Matrix(const Tile_Layout &layout,
                            const Residue_Basis &basis, MPI_Comm communicator,
                            const std::vector<P_Block<L>> &blocks,
                            const std::vector<int> &column_exponents,
                            std::optional<int> split)
    : layout(layout),
      basis(basis),
      communicator(communicator),
      blocks(blocks),
      column_exponents(column_exponents),
      split(split)
{
  tiles_in_range = std::max(1, max_range_width / layout.tile_size);
  num_ranges = (layout.num_tiles + tiles_in_range - 1) / tiles_in_range;
  find_segments();
  find_pairs();
  find_parts();
}

template <int L> void Gram_Matrix<L>::find_parts()
{
  // About 4 tasks for each thread in a batch of primes, so that the last ones
  // don't keep many threads waiting
  const double tasks = double(pairs.size()) * primes_in_batch(),
               parts = std::ceil(4.0 * num_threads() / std::max(1.0, tasks));
  std::vector<double> cost_until; // of the blocks up to each one
  double cost = 0;
  for(const auto &block : blocks)
    cost_until.push_back(cost += double(block.height) * block.columns.size()
                                 * block.columns.size());
  part_begin.assign(1, 0);
  for(size_t b = 0; b + 1 < blocks.size(); ++b)
    if(cost_until[b] >= cost * part_begin.size() / parts)
      part_begin.push_back(b + 1);
  part_begin.push_back(blocks.size());
}

template <int L> void Gram_Matrix<L>::find_segments()
{
  segments.resize(num_ranges);
  for(size_t b = 0; b < blocks.size(); ++b)
    {
      const auto &P = blocks[b];
      SDPB_ASSERT(P.height <= INT_MAX, "Too many rows in a block of P");
      const int rows = int(P.height);
      Segment *last = nullptr; // may still grow
      double nonzeros = 0;     // of last
      int last_range = 0;      // used only when last is set
      for(size_t c = 0; c < P.columns.size(); ++c)
        {
          const int range = P.columns[c] / layout.tile_size / tiles_in_range,
                    column = P.columns[c] - first_column(range),
                    first_row = P.first_row[c];
          if(first_row >= rows)
            continue;
          if(last && range == last_range && (!split || P.columns[c] != *split)
             && column == last->first_column + last->width)
            {
              const int top = std::min(last->first_row, first_row);
              const double here = nonzeros + rows - first_row;
              if(here >= (1 - max_share_of_zeros) * (last->width + 1.0)
                           * (rows - top))
                {
                  ++last->width;
                  last->first_row = top;
                  nonzeros = here;
                  continue;
                }
            }
          segments[range].push_back({b, c, column, 1, first_row, rows, {}});
          last = &segments[range].back();
          last_range = range;
          nonzeros = rows - first_row;
        }
    }
  // Segments have very different widths
  constexpr int piece_width = 16;
  for(int range = 0; range < num_ranges; ++range)
    for(auto &segment : segments[range])
      for(int c = 0; c < segment.width; c += piece_width)
        pieces.push_back(
          {&segment, range, c, std::min(piece_width, segment.width - c)});
  // Some tenths of a millisecond each. Shorter ones would make the threads
  // wait for the counters
  constexpr size_t entries_per_task = 16384;
  size_t num_entries = 0;
  conversion_begin.assign(1, 0);
  for(size_t k = 0; k < pieces.size(); ++k)
    {
      num_entries += size_t(pieces[k].segment->height()) * pieces[k].width;
      if(num_entries >= entries_per_task || k + 1 == pieces.size())
        {
          conversion_begin.push_back(k + 1);
          num_entries = 0;
        }
    }
}

template <int L> void Gram_Matrix<L>::find_pairs()
{
  struct Cost
  {
    int a, b;
    double products; // for one prime
  };
  std::vector<Cost> costs;
  for(int a = 0; a < num_ranges; ++a)
    for(int b = a; b < num_ranges; ++b)
      {
        double cost = 0;
        for_each_product(a, b, 0, blocks.size(),
                         [&](const Segment &left, const Segment &right) {
                           cost += double(left.width) * right.width
                                   * std::min(left.height(), right.height());
                         });
        if(cost > 0)
          costs.push_back({a, b, cost});
      }
  // The longest tasks come first, so that threads don't wait for one that
  // began last
  std::sort(costs.begin(), costs.end(), [](const Cost &x, const Cost &y) {
    return std::make_tuple(-x.products, x.a, x.b)
           < std::make_tuple(-y.products, y.a, y.b);
  });
  for(const auto &[a, b, cost] : costs)
    {
      auto &pair = pairs.emplace_back();
      pair.a = a;
      pair.b = b;
      pair.tiles = tiles_of_pair(a, b);
    }
  tiles_from.resize(layout.num_ranks);
  if(layout.num_ranks > 1)
    {
      std::vector<int> mine;
      for(const auto &pair : pairs)
        mine.insert(mine.end(), {pair.a, pair.b});
      std::vector<int> counts(layout.num_ranks),
        starts(layout.num_ranks + 1, 0);
      const int count = mpi_count(mine.size());
      MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT,
                    communicator);
      for(int r = 0; r < layout.num_ranks; ++r)
        starts[r + 1] = mpi_count(size_t(starts[r]) + counts[r]);
      std::vector<int> all(starts.back());
      MPI_Allgatherv(mine.data(), count, MPI_INT, all.data(), counts.data(),
                     starts.data(), MPI_INT, communicator);
      for(int r = 0; r < layout.num_ranks; ++r)
        for(int k = starts[r]; r != layout.rank && k < starts[r + 1]; k += 2)
          for(const auto &tile : tiles_of_pair(all[k], all[k + 1]))
            if(layout.is_local(tile.i, tile.j))
              tiles_from[r].push_back(tile);
    }
  for(int i = 0; i < layout.num_tiles; ++i)
    for(int j = i; j < layout.num_tiles; ++j)
      if(layout.is_local(i, j))
        owned.push_back({i, j});
}

template <int L>
void Gram_Matrix<L>::set_residues(const Piece &piece, const int batch,
                                  const int first_prime, const int num_primes)
{
  auto &[segment, range, first, width] = piece;
  const auto &P = blocks[segment->block];
  const size_t h = segment->height();
  for(int c = first; c < first + width; ++c)
    {
      const size_t stored = segment->first_stored + c;
      float *residues = segment->residues[batch % 2].data() + h * c;
      const size_t ld = h * segment->width;
      // P has no entries above the column's own first row, which may be below
      // the segment's
      const size_t zeros = P.first_row[stored] - segment->first_row;
      for(int p = 0; p < num_primes; ++p)
        std::fill_n(residues + ld * p, zeros, 0.0f);
      to_residues(
        basis, first_prime, num_primes, P.column(stored) + P.first_row[stored],
        h - zeros,
        column_exponents[first_column(range) + segment->first_column + c],
        residues + zeros, ld);
    }
}

template <int L>
void Gram_Matrix<L>::multiply(const Range_Pair &pair, const int part,
                              const int batch, const int prime_in_batch,
                              const int prime, double *sums) const
{
  const size_t m = range_width(pair.a), count = m * range_width(pair.b);
  std::fill_n(sums, count, 0.0);
  int terms
    = 0; // products added to an entry since the last reduction, at most
  size_t block = blocks.size(); // outside the range of block indices
  int terms_of_block = 0;
  for_each_product(
    pair.a, pair.b, part_begin[part], part_begin[part + 1],
    [&](const Segment &left, const Segment &right) {
      if(left.block != block)
        {
          // Rows up to max_exact_terms at a time are added below
          block = left.block;
          terms_of_block = std::min(left.rows, max_exact_terms);
          if(terms + terms_of_block > max_exact_terms)
            {
              reduce(basis, prime, count, sums);
              terms = 0;
            }
          terms += terms_of_block;
        }
      double *C = sums + left.first_column + m * right.first_column;
      const int first = std::max(left.first_row, right.first_row);
      // From the last row up, so that all pairs of segments of a block cut it
      // at the same rows
      for(int end = left.rows; end > first;)
        {
          const int begin = std::max(first, end - max_exact_terms);
          gemm_transposed(left.width, right.width, end - begin, 1,
                          left.residues[batch % 2].column(prime_in_batch)
                            + (begin - left.first_row),
                          left.height(),
                          right.residues[batch % 2].column(prime_in_batch)
                            + (begin - right.first_row),
                          right.height(), 1, C, m);
          end = begin;
          if(end > first)
            for(int c = 0; c < right.width; ++c)
              reduce(basis, prime, left.width, C + m * c);
        }
    });
  reduce(basis, prime, count, sums);
}

template <int L>
void Gram_Matrix<L>::compute(std::vector<Residue_Tile> &tiles, Update update)
{
  if(update == Update::initialize)
    parallel_for(owned.size(), [&](const size_t t) {
      const auto [i, j] = owned[t];
      auto &tile = tiles[layout.index(i, j)];
      tile = Residue_Tile(entries(i, j), basis.num_primes);
      std::fill_n(tile.data(), tile.size(), 0.0f);
    });
  for(auto &range : segments)
    for(auto &segment : range)
      for(auto &residues : segment.residues)
        residues = Array<float>(size_t(segment.height()) * segment.width,
                                primes_in_batch());
  Gram_Tasks(*this, tiles, update).run();
}

// The work of one compute() on all threads: the products of all pairs of ranges
// modulo all primes, and the messages with terms of other processes' tiles.
//
// Each term from another process is one message for each batch, a tile for its
// primes. Messages of a sender are awaited a few at a time, in the order in
// which it hands out their products. A sender with many unsent messages stops
// handing out products. Once those in hand are done, all messages up to some
// place in this order are ready, so that the first one missing is among those
// awaited: no two processes can wait for each other.
template <int L> class Gram_Matrix<L>::Gram_Tasks
{
public:
  Gram_Tasks(Gram_Matrix &gram, std::vector<Residue_Tile> &tiles,
             Update update);
  // Adds the products of all processes to the tiles of this one
  void run();

private:
  struct Message
  {
    Tile_Index tile;
    int batch;
  };
  struct Arrival
  {
    Message message;
    Array<char> data;
  };
  static constexpr int awaited_at_once = 64;

  Gram_Matrix &gram;
  const Tile_Layout &layout;
  const Residue_Basis &basis;
  std::vector<Residue_Tile> &tiles;
  const Update update;
  const size_t num_parts, num_conversions;
  std::deque<Batch> batches;
  std::vector<std::mutex> tile_mutex;
  std::atomic<int> batches_left;

  std::atomic<size_t> arrivals_left{0}, unsent{0};
  std::mutex arrivals_mutex;
  std::vector<std::shared_ptr<Arrival>> arrivals;
  // For each sender
  std::vector<std::vector<Message>> expected;
  std::vector<size_t> next_expected;
  Message_Pump pump;

  [[nodiscard]] int num_batches() const { return int(batches.size()); }
  [[nodiscard]] size_t num_products(const Batch &batch) const
  {
    return gram.pairs.size() * batch.num_primes * num_parts;
  }
  [[nodiscard]] int tag(const Message &message) const
  {
    return mpi_count(layout.index(message.tile.i, message.tile.j)
                       * num_batches()
                     + message.batch);
  }
  void make_batches();
  void expect_messages();
  // Called by the pump's thread, or before it runs
  void await_next(int sender);
  // Null if there is none
  [[nodiscard]] std::shared_ptr<Arrival> take_arrival();
  void add_arrival(const Arrival &arrival);

  // Terms of other processes' tiles
  void make_outgoing(Range_Pair &pair, int b);
  void send_outgoing(Range_Pair &pair, int b);

  // Each does one task of batch b. False if there is none that can be done now
  bool try_convert(int b);
  bool try_multiply(int b);
  void multiply(Range_Pair &pair, int b, int prime_in_batch, int part);
  // sums: the product of the two ranges modulo this prime
  void add_to_tiles(Range_Pair &pair, int b, int prime_in_batch,
                    const double *sums);
};

template <int L>
Gram_Matrix<L>::Gram_Tasks::Gram_Tasks(Gram_Matrix &gram,
                                       std::vector<Residue_Tile> &tiles,
                                       const Update update)
    : gram(gram),
      layout(gram.layout),
      basis(gram.basis),
      tiles(tiles),
      update(update),
      num_parts(gram.num_parts()),
      num_conversions(gram.conversion_begin.size() - 1),
      tile_mutex(layout.num_upper_tiles()),
      expected(layout.num_ranks),
      next_expected(layout.num_ranks, 0),
      pump(gram.communicator)
{
  make_batches();
  expect_messages();
}

template <int L> void Gram_Matrix<L>::Gram_Tasks::make_batches()
{
  const int primes_in_batch = gram.primes_in_batch();
  for(int p = 0; p < basis.num_primes; p += primes_in_batch)
    {
      auto &batch = batches.emplace_back();
      batch.first_prime = p;
      batch.num_primes = std::min(basis.num_primes - p, primes_in_batch);
      batch.conversions_left = num_conversions;
      batch.products_left = num_products(batch);
    }
  batches_left = gram.pairs.empty() ? 0 : num_batches();
  for(auto &pair : gram.pairs)
    for(int b = 0; b < std::min(2, num_batches()); ++b)
      pair.products_left[b] = batches[b].num_primes * num_parts;
}

template <int L> void Gram_Matrix<L>::Gram_Tasks::expect_messages()
{
  for(int r = 0; r < layout.num_ranks; ++r)
    for(int b = 0; b < num_batches(); ++b)
      for(const auto &tile : gram.tiles_from[r])
        {
          expected[r].push_back({tile, b});
          ++arrivals_left;
        }
  for(int r = 0; r < layout.num_ranks; ++r)
    for(int n = 0; n < awaited_at_once; ++n)
      await_next(r);
}

template <int L> void Gram_Matrix<L>::Gram_Tasks::await_next(const int sender)
{
  if(next_expected[sender] == expected[sender].size())
    return;
  const Message &message = expected[sender][next_expected[sender]++];
  const size_t count = gram.entries(message.tile.i, message.tile.j)
                       * batches[message.batch].num_primes;
  const size_t bytes = Packed_Residues::bytes(count);
  auto arrival
    = std::make_shared<Arrival>(Arrival{message, Array<char>(bytes, 1)});
  char *data = arrival->data.data();
  // The worker that adds the message frees it, so the pump must not keep it
  pump.receive(sender, tag(message), data, bytes,
               [this, sender, arrival = std::move(arrival)]() mutable {
                 {
                   const std::lock_guard<std::mutex> lock(arrivals_mutex);
                   arrivals.push_back(std::move(arrival));
                 }
                 await_next(sender);
               });
}

template <int L>
auto Gram_Matrix<L>::Gram_Tasks::take_arrival() -> std::shared_ptr<Arrival>
{
  if(layout.num_ranks == 1)
    return nullptr;
  const std::lock_guard<std::mutex> lock(arrivals_mutex);
  if(arrivals.empty())
    return nullptr;
  auto arrival = std::move(arrivals.back());
  arrivals.pop_back();
  return arrival;
}

template <int L>
void Gram_Matrix<L>::Gram_Tasks::add_arrival(const Arrival &arrival)
{
  const auto &[tile, b] = arrival.message;
  const size_t index = layout.index(tile.i, tile.j),
               size = gram.entries(tile.i, tile.j);
  const auto &batch = batches[b];
  const std::lock_guard<std::mutex> lock(tile_mutex[index]);
  Packed_Residues::add(arrival.data.data(), size * batch.num_primes,
                       tiles[index].column(batch.first_prime));
  for(int p = batch.first_prime; p < batch.first_prime + batch.num_primes; ++p)
    reduce(basis, p, size, tiles[index].column(p));
}

template <int L>
void Gram_Matrix<L>::Gram_Tasks::make_outgoing(Range_Pair &pair, const int b)
{
  if(layout.num_ranks == 1)
    return;
  auto &outgoing = pair.outgoing[b % 2];
  const std::lock_guard<std::mutex> lock(pair.mutex);
  if(!outgoing.empty())
    return;
  outgoing.resize(pair.tiles.size());
  for(size_t t = 0; t < pair.tiles.size(); ++t)
    if(const auto [i, j] = pair.tiles[t]; !layout.is_local(i, j))
      {
        outgoing[t] = Residue_Tile(gram.entries(i, j), batches[b].num_primes);
        std::fill_n(outgoing[t].data(), outgoing[t].size(), 0.0f);
      }
}

template <int L>
void Gram_Matrix<L>::Gram_Tasks::send_outgoing(Range_Pair &pair, const int b)
{
  auto &outgoing = pair.outgoing[b % 2];
  for(size_t t = 0; t < outgoing.size(); ++t)
    if(outgoing[t].size() > 0)
      {
        const auto [i, j] = pair.tiles[t];
        const size_t count = gram.entries(i, j) * batches[b].num_primes,
                     bytes = Packed_Residues::bytes(count);
        auto packed = std::make_shared<Array<char>>(bytes, 1);
        Packed_Residues::pack(outgoing[t].data(), count, packed->data());
        ++unsent;
        pump.send(layout.owner(i, j), tag({{i, j}, b}), packed->data(), bytes,
                  [this, packed] { --unsent; });
      }
  outgoing.clear();
}

template <int L>
void Gram_Matrix<L>::Gram_Tasks::add_to_tiles(Range_Pair &pair, const int b,
                                              const int prime_in_batch,
                                              const double *sums)
{
  const int prime = batches[b].first_prime + prime_in_batch;
  const size_t m = gram.range_width(pair.a);
  for(size_t t = 0; t < pair.tiles.size(); ++t)
    {
      const auto [i, j] = pair.tiles[t];
      const size_t height = layout.size(i), index = layout.index(i, j);
      const double *from = sums + (layout.begin(i) - gram.first_column(pair.a))
                           + m * (layout.begin(j) - gram.first_column(pair.b));
      const bool local = layout.is_local(i, j);
      const std::lock_guard<std::mutex> lock(local ? tile_mutex[index]
                                                   : pair.mutex);
      float *to = local ? tiles[index].column(prime)
                        : pair.outgoing[b % 2][t].column(prime_in_batch);
      for(int c = 0; c < layout.size(j); ++c)
        for(size_t r = 0; r < height; ++r)
          to[r + height * c] += float(from[r + m * c]);
      // A sum of two reduced residues is exact in a float. Local
      // tiles can already hold contributions from earlier row pieces.
      if(num_parts > 1
         || (local && (layout.num_ranks > 1 || update == Update::accumulate)))
        reduce(basis, prime, gram.entries(i, j), to);
    }
}

template <int L>
void Gram_Matrix<L>::Gram_Tasks::multiply(Range_Pair &pair, const int b,
                                          const int prime_in_batch,
                                          const int part)
{
  Scratch scratch;
  double *sums = scratch.get<double>(size_t(gram.range_width(pair.a))
                                     * gram.range_width(pair.b));
  gram.multiply(pair, part, b, prime_in_batch,
                batches[b].first_prime + prime_in_batch, sums);
  make_outgoing(pair, b);
  add_to_tiles(pair, b, prime_in_batch, sums);
  if(--pair.products_left[b % 2] == 0)
    {
      send_outgoing(pair, b);
      // Before the last product of this batch is counted, so before batch
      // b + 2 begins
      if(b + 2 < num_batches())
        pair.products_left[b % 2] = batches[b + 2].num_primes * num_parts;
    }
}

template <int L> bool Gram_Matrix<L>::Gram_Tasks::try_convert(const int b)
{
  auto &batch = batches[b];
  if(batch.next_conversion >= num_conversions
     || (b >= 2 && batches[b - 2].products_left != 0))
    return false;
  const size_t c = batch.next_conversion++;
  if(c >= num_conversions)
    return false;
  for(size_t k = gram.conversion_begin[c]; k < gram.conversion_begin[c + 1];
      ++k)
    gram.set_residues(gram.pieces[k], b, batch.first_prime, batch.num_primes);
  --batch.conversions_left;
  return true;
}

template <int L> bool Gram_Matrix<L>::Gram_Tasks::try_multiply(const int b)
{
  auto &batch = batches[b];
  const bool in_order
    = b == 0 || batches[b - 1].next_product >= num_products(batches[b - 1]);
  if(!in_order || batch.conversions_left != 0
     || batch.next_product >= num_products(batch))
    return false;
  const size_t k = batch.next_product++;
  if(k >= num_products(batch))
    return false;
  const size_t of_pair = batch.num_primes * num_parts, l = k % of_pair;
  multiply(gram.pairs[k / of_pair], b, int(l % batch.num_primes),
           int(l / batch.num_primes));
  if(--batch.products_left == 0)
    --batches_left;
  return true;
}

template <int L> void Gram_Matrix<L>::Gram_Tasks::run()
{
  const size_t max_unsent = 4 * size_t(num_threads());
  pump.run_with_workers(
    [&] { return batches_left == 0 && arrivals_left == 0; },
    [&](const auto &done) {
      int first = 0; // batches before it are handed out
      const auto work_on
        = [&](const int b) { return try_convert(b) || try_multiply(b); };
      while(!done())
        {
          if(const auto arrival = take_arrival())
            {
              add_arrival(*arrival);
              --arrivals_left;
              continue;
            }
          while(first < num_batches()
                && batches[first].next_product >= num_products(batches[first]))
            ++first;
          // The other processes may be slower to take the messages than this
          // one to make them
          const bool may_work = unsent < max_unsent;
          if(!(may_work && first < num_batches()
               && (work_on(first)
                   || (first + 1 < num_batches() && work_on(first + 1)))))
            {
#if defined(__x86_64__)
              // Give workers time to update the counters before polling again.
              for(int k = 0; k < 256; ++k)
                _mm_pause();
#endif
              std::this_thread::yield();
            }
        }
    });
}
}
