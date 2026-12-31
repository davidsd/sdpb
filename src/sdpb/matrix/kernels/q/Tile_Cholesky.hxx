// Cholesky factorization Q = R^T R of a positive definite matrix distributed
// by tiles, with threads in each process.
//
// The remainder Q - R^T R stays in residues (unit_scale_residues.hxx) until
// its row of tiles is factored: an update is one matrix product of doubles for
// each prime, and each entry is converted to a long number once. Every tile
// keeps count of the panels that were subtracted from it. A thread that is
// free takes the most urgent tile that can go on (Tile_Queue.hxx), so there is
// no fixed share of work and no wait at the end of a panel.
//
// The panels are subtracted from a whole group of tiles at a time
// (Tile_Layout.hxx), up to those of the group of rows just above. These last
// ones are subtracted from each tile by itself, so that the next diagonal tile
// is ready soon.
#pragma once

#include "sdpb/matrix/kernels/q/Message_Pump.hxx"
#include "sdpb/matrix/kernels/q/Tile_Layout.hxx"
#include "sdpb/matrix/kernels/q/Tile_Queue.hxx"
#include "sdpb/matrix/kernels/q/unit_scale_residues.hxx"

#include "sdpb/matrix/kernels/Array.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"

#include "sdpb/matrix/kernels/dense_dot.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

namespace Sdpb::kernels
{
// S = U^T U for the upper triangle of S, in place. The diagonal of the result
// holds 1 / U_ii in inverse_diagonal. Returns false if a pivot isn't above
// error, the bound on the error of S; U is then the identity, so that whoever
// waits for it can go on.
template <int L>
bool cholesky_of_tile(const Array_View<Fixed_Float<L>> &S,
                      const Fixed_Float<L> &error,
                      Fixed_Float<L> *inverse_diagonal)
{
  const size_t n = S.height;
  const Fixed_Float<L> one = kernels::from_double<L>(1);
  for(size_t j = 0; j < n; ++j)
    {
      for(size_t i = 0; i < j; ++i)
        S(i, j) = kernels::subtract_strided_dot_upper<L>(
                    S(i, j), S.column(i), 1, S.column(j), 1, int(i))
                  * inverse_diagonal[i];
      const Fixed_Float<L> pivot = kernels::subtract_strided_dot_upper<L>(
        S(j, j), S.column(j), 1, S.column(j), 1, int(j));
      if(!(error < pivot))
        {
          for(size_t c = 0; c < n; ++c)
            {
              for(size_t r = 0; r < n; ++r)
                S(r, c) = r == c ? one : Fixed_Float<L>();
              inverse_diagonal[c] = one;
            }
          return false;
        }
      S(j, j) = kernels::sqrt(pivot);
      inverse_diagonal[j] = one / S(j, j);
    }
  return true;
}

// X := U^{-T} X for upper triangular U. Both are contiguous
template <int L>
void solve_transposed_tile(const Array_View<const Fixed_Float<L>> &U,
                           const Fixed_Float<L> *inverse_diagonal,
                           const Array_View<Fixed_Float<L>> &X)
{
  kernels::triangular_solve<L>(int(X.height), int(X.width), U.data, X.data,
                               [&](const int i, const Fixed_Float<L> &x) {
                                 return x * inverse_diagonal[i];
                               });
}
// X := U^{-1} X, for the few right-hand sides of Q_System
template <int L>
void solve_tile(const Array_View<const Fixed_Float<L>> &U,
                const Fixed_Float<L> *inverse_diagonal,
                const Array_View<Fixed_Float<L>> &X)
{
  const size_t n = X.height;
  for(size_t c = 0; c < X.width; ++c)
    {
      Fixed_Float<L> *x = X.column(c);
      if(n == 0)
        continue;
      x[n - 1] = x[n - 1] * inverse_diagonal[n - 1];
      for(size_t r = n - 1; r-- > 0;)
        x[r] = kernels::subtract_strided_dot_upper<L>(
                 x[r], U.data + r + U.ld * (r + 1), U.ld, x + r + 1, 1,
                 int(n - r - 1))
               * inverse_diagonal[r];
    }
}

template <int L> class Tile_Cholesky
{
public:
  Tile_Cholesky(const Tile_Layout &layout, const Residue_Basis &basis,
                MPI_Comm communicator)
      : layout(layout),
        basis(basis),
        communicator(communicator),
        remainders(layout.num_upper_tiles()),
        factors(layout.num_upper_tiles()),
        diagonal_error(kernels::ldexp(
          kernels::from_double<L>(2 * std::sqrt(double(layout.order))),
          -basis.num_bits)),
        pump(communicator)
  {}

  // The matrix to factor: for each local tile (i, j), i <= j, its residues,
  // reduced. They are consumed. Of a diagonal tile the upper triangle is read.
  // No entry may be above 1 in absolute value.
  std::vector<Residue_Tile> &matrix() { return remainders; }

  // Collective. False on every process if R can't be computed with the bits
  // there are: a pivot on any wasn't above its error, or R has an entry or a
  // column too large for a positive definite matrix.
  [[nodiscard]] bool factor();

  // Tile (i, j), i <= j, of the factor R, in a local tile after factor()
  [[nodiscard]] const Array<Fixed_Float<L>> &
  R_tile(const int i, const int j) const
  {
    return factors[layout.index(i, j)].values;
  }
  // The inverses of R's diagonal in tile (k, k), k local
  [[nodiscard]] const Fixed_Float<L> *inverse_diagonal(const int k) const
  {
    return factors[layout.index(k, k)].values.column(layout.size(k));
  }

private:
  // Columns that one task solves
  static constexpr int columns_per_task = 32;
  // Rows of a tile that are converted and solved at a time. Within a strip the
  // sums are of long numbers, between strips they are products of residues.
  static constexpr int strip_height = 16;
  // How many panels ahead of the first unfinished one messages are awaited
  static constexpr int receive_window = 24;

  struct Progress // of a local tile or group, guarded by the mutex
  {
    int panels_subtracted = 0;
    bool in_queue = false; // or being worked on
    int parts_left = 0;    // of a tile's solve
  };
  struct R_Tile
  {
    // The tile of R. A diagonal tile has one more column, the inverses of its
    // diagonal
    Array<Fixed_Float<L>> values;
    Residue_Tile residues;
    // of the residues: by updates of local tiles, or by solves of local tiles
    // in the row of a diagonal tile
    int uses_left = 0;
    bool available = false;
  };

  const Tile_Layout layout;
  const Residue_Basis &basis;
  MPI_Comm communicator;
  std::vector<Residue_Tile> remainders;
  std::vector<R_Tile> factors;
  // Entries of R are cut off below u = 2^(-num_bits). So a diagonal entry
  // of Q - R^T R, R's columns having norm at most 1, comes out too large by at
  // most 2 u sum_k |R_kj| <= 2 u sqrt(N). A pivot below that says nothing
  // about Q. The double square root only estimates the rounding threshold, to
  // a relative error of order machine epsilon.
  const Fixed_Float<L> diagonal_error;

  // Under mutex, advance each tile from one task to the next. The queue
  // hands each task to just one worker. Simultaneous solves write
  // disjoint columns and the last one publishes the tile under mutex.
  std::mutex mutex;
  std::vector<Progress> progress, group_progress;
  std::vector<int> received_in_panel, awaited_in_panel;
  int first_unfinished_panel = 0, next_panel_to_await = 0;
  std::atomic<size_t> tiles_left{0};
  std::atomic<bool> positive{true};
  // Of R's columns, this process's part. Under mutex until factor() ends
  std::vector<double> squared_norms;
  Tile_Queue queue;
  Message_Pump pump;

  [[nodiscard]] size_t count(const int i, const int j) const
  {
    return size_t(layout.size(i)) * layout.size(j);
  }
  void run(const Tile_Task &task);
  void run_factor(int k);
  void run_convert(int k, int j);
  void run_solve(int k, int j, int part);
  void run_update(int i, int j);
  void run_update_group(int I, int J);
  // tile(i, j) for the tiles of a group
  template <class Body>
  void for_each_tile(const int I, const int J, const Body &tile) const
  {
    for(int i = layout.group_begin(I); i < layout.group_end(I); ++i)
      for(int j = std::max(i, layout.group_begin(J)); j < layout.group_end(J);
          ++j)
        tile(i, j);
  }
  // The panels that are subtracted from whole groups in the rows of group I
  static int panels_for_group(const int I)
  {
    return std::max(0, Tile_Layout::group_begin(I - 1));
  }
  // The panels from first up to the returned one, before end, are available
  // (available(k)), and their products with tiles are exact in one sum
  template <class Available>
  [[nodiscard]] int end_of_available_panels(int first, int end,
                                            const Available &available) const;
  // Rows of Q in tiles begin .. end - 1
  [[nodiscard]] size_t rows_of(const int begin, const int end) const
  {
    return std::min(layout.order, layout.begin(end)) - layout.begin(begin);
  }
  void gather(int first, int last, int begin, int end, int p, float *to) const;
  void subtract_panels(int first, int last, int i0, int i1, int j0, int j1);
  void release(int i, int j, int first, int last,
               std::vector<Residue_Tile> &unused);
  [[nodiscard]] bool is_available(const int k, const int i, const int j) const
  {
    return factors[layout.index(k, i)].available
           && factors[layout.index(k, j)].available;
  }
  [[nodiscard]] bool is_available_for_group(int k, int I, int J) const;
  template <class Solve>
  void solve_strip(const Residue_Tile &remainder, const Residue_Tile &diagonal,
                   Residue_Tile &residues,
                   const Array_View<Fixed_Float<L>> &values, size_t row,
                   size_t first, size_t width, const Solve &solve) const;
  void advance(int i, int j);
  void advance_group(int I, int J);
  void make_available(int k, int j);
  void send(int k, int j);
  void await_panels();
  void add_squares(int k, int j, size_t first, size_t width);
  void finish_tile(int k, int j);
};

template <int L> bool Tile_Cholesky<L>::factor()
{
  const int T = layout.num_tiles;
  progress.assign(layout.num_upper_tiles(), {});
  group_progress.assign(layout.index(0, layout.num_groups), {});
  for(int j = 0; j < T; ++j)
    for(int i = 0; i <= j; ++i)
      progress[layout.index(i, j)].panels_subtracted
        = panels_for_group(layout.group(i));
  received_in_panel.assign(T, 0);
  awaited_in_panel.assign(T, 0);
  first_unfinished_panel = next_panel_to_await = 0;
  positive = true;
  squared_norms.assign(layout.order, 0);
  size_t local = 0;
  // How many updates of local tiles use tile (k, a): every local (a, j) and
  // (i, a) with k < i <= a <= j
  std::vector<int> row_tiles(T, 0);
  for(int j = 0; j < T; ++j)
    for(int i = 0; i <= j; ++i)
      if(layout.is_local(i, j))
        {
          ++local;
          ++row_tiles[i];
        }
  for(int a = 0; a < T; ++a)
    {
      int above = 0; // local (i, a), k < i < a
      for(int k = a; k >= 0; --k)
        {
          auto &tile = factors[layout.index(k, a)];
          tile.available = false;
          tile.uses_left = k == a ? row_tiles[a] - layout.is_local(a, a)
                                  : row_tiles[a] + above;
          if(tile.uses_left > 0 && !layout.is_local(k, a))
            ++awaited_in_panel[k];
          if(k < a && layout.is_local(k, a))
            ++above;
        }
    }
  tiles_left = local;
  const bool alone = layout.num_ranks == 1;
  if(!alone)
    {
      const std::lock_guard<std::mutex> lock(mutex);
      await_panels();
    }
  {
    const std::lock_guard<std::mutex> lock(mutex);
    for(int J = 0; J < layout.num_groups; ++J)
      for(int I = 0; I <= J; ++I)
        if(layout.is_local(layout.group_begin(I), layout.group_begin(J)))
          advance_group(I, J);
  }
  pump.run_with_workers([&] { return tiles_left == 0; },
                        [&](const auto &done) {
                          while(!done())
                            if(const auto task = queue.pop())
                              run(*task);
                            else
                              std::this_thread::yield();
                        });
  int all_positive = positive;
  if(!alone)
    {
      MPI_Allreduce(MPI_IN_PLACE, &all_positive, 1, MPI_INT, MPI_MIN,
                    communicator);
      MPI_Allreduce(MPI_IN_PLACE, squared_norms.data(), layout.order,
                    MPI_DOUBLE, MPI_SUM, communicator);
    }
  // Residues tell R^T R = Q only up to multiples of the product of all primes,
  // which is above 2 (1 + 2^-12) in units of 1. So a number that is too large
  // can come back as a small one, and a wrong R can have positive pivots. This
  // happens if Q isn't positive definite, or if rounding made a pivot near its
  // error too small. add_squares() finds entries of R from 1 on. Without them
  // no entry of Q is above 1, and none of R^T R is above the largest squared
  // norm of R's columns. If that is at most 1, but for rounding, the two differ
  // by too little for a multiple: they are equal.
  return all_positive
         && std::all_of(squared_norms.begin(), squared_norms.end(),
                        [](const double x) { return x <= 1 + 0x1p-13; });
}

template <int L> void Tile_Cholesky<L>::run(const Tile_Task &task)
{
  switch(task.work)
    {
    case Tile_Work::factor: return run_factor(task.i);
    case Tile_Work::convert: return run_convert(task.i, task.j);
    case Tile_Work::solve: return run_solve(task.i, task.j, task.part);
    case Tile_Work::update: return run_update(task.i, task.j);
    case Tile_Work::update_group: return run_update_group(task.i, task.j);
    }
  SDPB_LOGIC_ERROR("Unknown Tile_Work: ", int(task.work));
}

// Puts the next task of local tile (i, j) into the queue if it can be done.
// The mutex is held.
template <int L> void Tile_Cholesky<L>::advance(const int i, const int j)
{
  auto &tile = progress[layout.index(i, j)];
  const int I = layout.group(i);
  if(tile.in_queue
     || group_progress[layout.index(I, layout.group(j))].panels_subtracted
          < panels_for_group(I))
    return;
  const int k = tile.panels_subtracted;
  if(k < i)
    {
      if(!is_available(k, i, j))
        return;
      queue.push({Tile_Work::update, i, j, 0});
    }
  else if(i == j)
    queue.push({Tile_Work::factor, i, i, 0});
  else
    {
      if(!factors[layout.index(i, i)].available)
        return;
      const int width = layout.size(j);
      tile.parts_left = (width + columns_per_task - 1) / columns_per_task;
      auto &factor = factors[layout.index(i, j)];
      factor.values = Array<Fixed_Float<L>>(layout.size(i), width);
      factor.residues = Residue_Tile(count(i, j), basis.num_primes);
      for(int part = 0; part < tile.parts_left; ++part)
        queue.push({Tile_Work::solve, i, j, part});
    }
  tile.in_queue = true;
}

template <int L>
bool Tile_Cholesky<L>::is_available_for_group(const int k, const int I,
                                              const int J) const
{
  bool all = true;
  for(const int G : {I, J})
    for(int a = layout.group_begin(G); a < layout.group_end(G); ++a)
      all = all && factors[layout.index(k, a)].available;
  return all;
}

// The same for the panels that are subtracted from a whole group, and then for
// its tiles
template <int L> void Tile_Cholesky<L>::advance_group(const int I, const int J)
{
  auto &group = group_progress[layout.index(I, J)];
  if(group.in_queue)
    return;
  if(group.panels_subtracted == panels_for_group(I))
    for_each_tile(I, J, [&](const int i, const int j) { advance(i, j); });
  else if(is_available_for_group(group.panels_subtracted, I, J))
    {
      queue.push({Tile_Work::update_group, I, J, 0});
      group.in_queue = true;
    }
}

// Tile (k, j) of the factor can be used here. The mutex is held.
template <int L>
void Tile_Cholesky<L>::make_available(const int k, const int j)
{
  factors[layout.index(k, j)].available = true;
  if(k == j)
    {
      for(int a = k + 1; a < layout.num_tiles; ++a)
        if(layout.is_local(k, a))
          advance(k, a);
      return;
    }
  // It is a factor of the products for row j and for column j
  const int J = layout.group(j), next = layout.group(k) + 1;
  const auto is_local = [&](const int I, const int A) {
    return layout.is_local(layout.group_begin(I), layout.group_begin(A));
  };
  if(J > next)
    {
      for(int A = J; A < layout.num_groups; ++A)
        if(is_local(J, A))
          advance_group(J, A);
      for(int I = next + 1; I < J; ++I)
        if(is_local(I, J))
          advance_group(I, J);
    }
  else
    for(int a = j; a < layout.num_tiles; ++a)
      if(layout.is_local(j, a))
        advance(j, a);
  for(int i = k + 1; i < std::min(j, layout.group_end(next)); ++i)
    if(layout.is_local(i, j))
      advance(i, j);
}

// Rows row .. row + strip_height - 1 of columns first .. first + width - 1 of
// a tile of R, from the rows above them:  U^T R = S - (U above)^T (R above),
// with U the strip's part of the diagonal tile. solve(strip) does the rest,
// U^{-T} from the left, in place.
template <int L>
template <class Solve>
void Tile_Cholesky<L>::solve_strip(const Residue_Tile &remainder,
                                   const Residue_Tile &diagonal,
                                   Residue_Tile &residues,
                                   const Array_View<Fixed_Float<L>> &values,
                                   const size_t row, const size_t first,
                                   const size_t width,
                                   const Solve &solve) const
{
  const size_t n = values.height, h = std::min<size_t>(strip_height, n - row),
               entries = h * width, P = basis.num_primes;
  Scratch scratch;
  double *strip = scratch.get<double>(entries * P);
  Fixed_Float<L> *solved = scratch.get<Fixed_Float<L>>(entries);
  for(size_t p = 0; p < P; ++p)
    {
      const float *from = remainder.column(p) + row + n * first;
      for(size_t c = 0; c < width; ++c)
        std::copy_n(from + n * c, h, strip + entries * p + h * c);
      // Exact without a reduction, since a tile has at most max_exact_terms
      // rows
      if(row > 0)
        gemm_transposed(h, width, row, -1, diagonal.column(p) + n * row, n,
                        residues.column(p) + n * first, n, 1,
                        strip + entries * p, h);
    }
  from_residues(basis, strip, entries, entries, solved);
  solve(Array_View<Fixed_Float<L>>(solved, h, width, h));
  to_residues(basis, 0, basis.num_primes, solved, entries, 0, strip, entries);
  for(size_t c = 0; c < width; ++c)
    std::copy_n(solved + h * c, h, values.column(first + c) + row);
  for(size_t p = 0; p < P; ++p)
    for(size_t c = 0; c < width; ++c)
      std::copy_n(strip + entries * p + h * c, h,
                  residues.column(p) + row + n * (first + c));
}

template <int L> void Tile_Cholesky<L>::run_factor(const int k)
{
  const size_t n = layout.size(k), index = layout.index(k, k);
  auto &tile = factors[index];
  Array<Fixed_Float<L>> values(n, n + 1);
  Residue_Tile residues(n * n, basis.num_primes);
  std::fill_n(values.data(), n * n, Fixed_Float<L>());
  std::fill_n(residues.data(), residues.size(), 0.0f);
  Fixed_Float<L> *inverse_diagonal = values.column(n);
  const auto square = values.view().block(0, 0, n, n);
  for(size_t row = 0; row < n; row += strip_height)
    solve_strip(remainders[index], residues, residues, square, row, row,
                n - row, [&](const Array_View<Fixed_Float<L>> &strip) {
                  const size_t h = strip.height;
                  const auto corner = strip.block(0, 0, h, h);
                  if(!cholesky_of_tile<L>(corner, diagonal_error,
                                          inverse_diagonal + row))
                    positive = false;
                  solve_transposed_tile<L>(
                    corner, inverse_diagonal + row,
                    strip.block(0, h, h, strip.width - h));
                });
  remainders[index] = Residue_Tile();
  tile.values = std::move(values);
  add_squares(k, k, 0, n);
  if(tile.uses_left > 0)
    tile.residues = std::move(residues);
  finish_tile(k, k);
}

template <int L>
void Tile_Cholesky<L>::run_solve(const int k, const int j, const int part)
{
  const size_t n = layout.size(k), index = layout.index(k, j),
               first = size_t(part) * columns_per_task,
               width
               = std::min<size_t>(columns_per_task, layout.size(j) - first);
  auto &tile = factors[index];
  auto &diagonal = factors[layout.index(k, k)];
  for(size_t row = 0; row < n; row += strip_height)
    solve_strip(
      remainders[index], diagonal.residues, tile.residues, tile.values.view(),
      row, first, width, [&](const Array_View<Fixed_Float<L>> &strip) {
        const size_t h = strip.height;
        Scratch scratch;
        const Array_View<Fixed_Float<L>> corner(
          scratch.get<Fixed_Float<L>>(h * h), h, h, h);
        for(size_t c = 0; c < h; ++c)
          std::copy_n(&diagonal.values(row, row + c), h, corner.column(c));
        solve_transposed_tile<L>(corner, diagonal.values.column(n) + row,
                                 strip);
      });
  add_squares(k, j, first, width);
  Residue_Tile unused; // freed after the mutex is released
  {
    const std::lock_guard<std::mutex> lock(mutex);
    if(--progress[index].parts_left > 0)
      return;
    if(--diagonal.uses_left == 0)
      unused = std::move(diagonal.residues);
  }
  remainders[index] = Residue_Tile();
  if(tile.uses_left == 0)
    tile.residues = Residue_Tile();
  finish_tile(k, j);
}

// Columns first .. first + width - 1 of tile (k, j) of R were computed here.
// Their part of squared_norms, and whether every entry is below 1: the residues
// of a larger one lack its integer part.
template <int L>
void Tile_Cholesky<L>::add_squares(const int k, const int j,
                                   const size_t first, const size_t width)
{
  const auto &R = R_tile(k, j);
  std::vector<double> squares(width, 0);
  for(size_t c = 0; c < width; ++c)
    {
      const size_t rows = k == j ? first + c + 1 : layout.size(k);
      for(size_t r = 0; r < rows; ++r)
        {
          const auto &x = R(r, first + c);
          if(!x.is_zero() && x.exponent > 0)
            positive = false;
          const double rounded = kernels::to_double(x);
          squares[c] += rounded * rounded;
        }
    }
  const std::lock_guard<std::mutex> lock(mutex);
  for(size_t c = 0; c < width; ++c)
    squared_norms[layout.begin(j) + first + c] += squares[c];
}

// A tile of the factor was computed here
template <int L> void Tile_Cholesky<L>::finish_tile(const int k, const int j)
{
  send(k, j);
  const std::lock_guard<std::mutex> lock(mutex);
  make_available(k, j);
  // last: the threads leave when no tile is left
  --tiles_left;
}

template <int L> void Tile_Cholesky<L>::send(const int k, const int j)
{
  if(layout.num_ranks == 1)
    return;
  const auto &values = factors[layout.index(k, j)].values;
  const auto receivers = k == j ? layout.receivers_of_diagonal(k)
                                : layout.receivers_of_panel_tile(k, j);
  for(const int receiver : receivers)
    pump.send(receiver, mpi_count(layout.index(k, j)), values.data(),
              values.size() * sizeof(Fixed_Float<L>), {});
}

// Asks for the tiles of the next panels. The mutex is held.
template <int L> void Tile_Cholesky<L>::await_panels()
{
  while(first_unfinished_panel < layout.num_tiles
        && received_in_panel[first_unfinished_panel]
             == awaited_in_panel[first_unfinished_panel]
        && first_unfinished_panel < next_panel_to_await)
    ++first_unfinished_panel;
  const int end
    = std::min(layout.num_tiles, first_unfinished_panel + receive_window);
  for(; next_panel_to_await < end; ++next_panel_to_await)
    {
      const int k = next_panel_to_await;
      for(int j = k; j < layout.num_tiles; ++j)
        {
          auto &tile = factors[layout.index(k, j)];
          if(layout.is_local(k, j) || tile.uses_left == 0)
            continue;
          tile.values = Array<Fixed_Float<L>>(
            layout.size(k), layout.size(j) + (j == k ? 1 : 0));
          pump.receive(layout.owner(k, j), mpi_count(layout.index(k, j)),
                       tile.values.data(),
                       tile.values.size() * sizeof(Fixed_Float<L>),
                       [this, k, j] {
                         const std::lock_guard<std::mutex> lock(mutex);
                         ++received_in_panel[k];
                         queue.push({Tile_Work::convert, k, j, 0});
                         await_panels();
                       });
        }
    }
}

template <int L> void Tile_Cholesky<L>::run_convert(const int k, const int j)
{
  auto &tile = factors[layout.index(k, j)];
  Residue_Tile residues(count(k, j), basis.num_primes);
  to_residues(basis, 0, basis.num_primes, tile.values.data(), count(k, j), 0,
              residues.data(), residues.height());
  tile.residues = std::move(residues);
  // The solves use the numbers of a diagonal tile too
  if(k != j)
    tile.values = Array<Fixed_Float<L>>();
  const std::lock_guard<std::mutex> lock(mutex);
  make_available(k, j);
}

template <int L>
template <class Available>
int Tile_Cholesky<L>::end_of_available_panels(const int first, const int end,
                                              const Available &available) const
{
  int last = first, terms = 0;
  while(last < end && terms + layout.size(last) <= max_exact_terms
        && available(last))
    terms += layout.size(last++);
  return last;
}

// The residues modulo prime p of R's rows in panels first .. last - 1 and
// columns in tiles begin .. end - 1, as one column-major matrix. Products of
// matrices of a few hundred rows and columns are up to twice as fast as those
// of single tiles with all threads at work, also with the copy.
template <int L>
void Tile_Cholesky<L>::gather(const int first, const int last, const int begin,
                              const int end, const int p, float *to) const
{
  const size_t height = rows_of(first, last);
  for(int j = begin; j < end; ++j)
    for(int k = first; k < last; ++k)
      {
        const size_t h = layout.size(k);
        const float *from = factors[layout.index(k, j)].residues.column(p);
        float *corner = to + rows_of(first, k) + height * rows_of(begin, j);
        for(int c = 0; c < layout.size(j); ++c)
          std::copy_n(from + h * c, h, corner + height * c);
      }
}

// Subtracts the products of panels first .. last - 1 from the tiles (i, j),
// i <= j, of tile rows i0 .. i1 - 1 and tile columns j0 .. j1 - 1: either all
// i < all j or the same range twice
template <int L>
void Tile_Cholesky<L>::subtract_panels(const int first, const int last,
                                       const int i0, const int i1,
                                       const int j0, const int j1)
{
  const bool diagonal = i0 == j0;
  const size_t k = rows_of(first, last), m = rows_of(i0, i1),
               n = rows_of(j0, j1);
  Scratch scratch;
  float *left = scratch.get<float>(k * m),
        *right = diagonal ? left : scratch.get<float>(k * n);
  double *C = scratch.get<double>(m * n);
  // body(remainder of the tile, its corner in C, its height, its width)
  const auto for_each_tile = [&](const int p, const auto &body) {
    for(int j = j0; j < j1; ++j)
      for(int i = i0; i < std::min(i1, j + 1); ++i)
        body(remainders[layout.index(i, j)].column(p),
             C + rows_of(i0, i) + m * rows_of(j0, j), size_t(layout.size(i)),
             size_t(layout.size(j)));
  };
  for(int p = 0; p < basis.num_primes; ++p)
    {
      gather(first, last, i0, i1, p, left);
      if(!diagonal)
        gather(first, last, j0, j1, p, right);
      for_each_tile(p, [&](const float *from, double *to, const size_t height,
                           const size_t width) {
        for(size_t c = 0; c < width; ++c)
          std::copy_n(from + height * c, height, to + m * c);
      });
      if(diagonal) // the upper tiles only
        for(int j = j0; j < j1; ++j)
          gemm_transposed(rows_of(i0, j + 1), layout.size(j), k, -1, left, k,
                          right + k * rows_of(j0, j), k, 1,
                          C + m * rows_of(j0, j), m);
      else
        gemm_transposed(m, n, k, -1, left, k, right, k, 1, C, m);
      for_each_tile(p, [&](float *to, double *from, const size_t height,
                           const size_t width) {
        for(size_t c = 0; c < width; ++c)
          {
            reduce(basis, p, height, from + m * c);
            std::copy_n(from + m * c, height, to + height * c);
          }
      });
    }
}

// Tile (i, j) has seen panels first .. last - 1. The residues that no other
// tile needs are moved to unused, to be freed after the mutex is released. The
// mutex is held.
template <int L>
void Tile_Cholesky<L>::release(const int i, const int j, const int first,
                               const int last,
                               std::vector<Residue_Tile> &unused)
{
  for(int k = first; k < last; ++k)
    {
      for(const int a : {i, j})
        {
          auto &used = factors[layout.index(k, a)];
          if(--used.uses_left == 0)
            unused.push_back(std::move(used.residues));
          if(i == j)
            break;
        }
    }
}

template <int L> void Tile_Cholesky<L>::run_update(const int i, const int j)
{
  auto &tile = progress[layout.index(i, j)];
  const int first = tile.panels_subtracted;
  int last;
  {
    const std::lock_guard<std::mutex> lock(mutex);
    last = end_of_available_panels(
      first, i, [&](const int k) { return is_available(k, i, j); });
  }
  subtract_panels(first, last, i, i + 1, j, j + 1);
  std::vector<Residue_Tile> unused;
  const std::lock_guard<std::mutex> lock(mutex);
  release(i, j, first, last, unused);
  tile.panels_subtracted = last;
  tile.in_queue = false;
  advance(i, j);
}

template <int L>
void Tile_Cholesky<L>::run_update_group(const int I, const int J)
{
  auto &group = group_progress[layout.index(I, J)];
  const int first = group.panels_subtracted;
  int last;
  {
    const std::lock_guard<std::mutex> lock(mutex);
    last
      = end_of_available_panels(first, panels_for_group(I), [&](const int k) {
          return is_available_for_group(k, I, J);
        });
  }
  subtract_panels(first, last, layout.group_begin(I), layout.group_end(I),
                  layout.group_begin(J), layout.group_end(J));
  std::vector<Residue_Tile> unused;
  const std::lock_guard<std::mutex> lock(mutex);
  for_each_tile(I, J, [&](const int i, const int j) {
    release(i, j, first, last, unused);
  });
  group.panels_subtracted = last;
  group.in_queue = false;
  advance_group(I, J);
}
}
