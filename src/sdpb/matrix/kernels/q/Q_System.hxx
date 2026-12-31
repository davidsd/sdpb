// The linear system Q y = r of an iteration, Q = sum_j P_j^T P_j over the
// blocks of all processes: forms Q, factors it and solves with it.
//
//   Q_System<L> system(communicator, N);
//   system.syrk(blocks);
//   if(!system.cholesky()) ... // Q is not positive definite at this precision
//   system.solve(rhs);         // as often as needed
//
// Between syrk() and cholesky() Q exists only as residues, scaled so that its
// diagonal is of order one.
//
// All operations are collective. MPI must allow calls from any one thread at
// a time.
#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/kernels/q/Gram_Matrix.hxx"
#include "sdpb/matrix/kernels/q/Process_Sum.hxx"
#include "sdpb/matrix/kernels/q/Tile_Cholesky.hxx"

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <vector>

namespace Sdpb::kernels
{
// Short enough that the chain of diagonal tiles, which can't be shared out, is
// quick. The large products are of whole groups of tiles, so they are fast
// with small tiles too.
constexpr int default_tile_size = 64;

template <int L> class Q_System
{
public:
  // order: the number of columns of every P_j.
  // tile_size: rows and columns of a tile. The factor's last bits depend on it.
  Q_System(MPI_Comm communicator, int order,
           int tile_size = default_tile_size);
  ~Q_System();
  Q_System(const Q_System &) = delete;
  Q_System &operator=(const Q_System &) = delete;

  Q_System(Q_System &&) = delete;
  Q_System &operator=(Q_System &&) = delete;

  [[nodiscard]] MPI_Comm comm() const { return communicator; }
  [[nodiscard]] int order() const { return layout.order; }
  // Forget Q and its factor
  void clear()
  {
    unfactored_Q.reset();
    factored_Q.reset();
  }

  // Q := P^T P. blocks: those of this process, each block on one process only
  // num_bits: kept of each entry of the scaled P. The same on all
  // processes for all three ways of forming Q.
  void syrk(const std::vector<P_Block<L>> &blocks, int num_bits = max_bits);

  // The columns of a local block from the second argument on, and optionally
  // those of a later range too. The view lasts until the next call. A range is
  // asked for alone before the calls that combine it with later ones.
  using Read_Piece
    = std::function<P_Block<L>(size_t, int, std::optional<int>)>;
  // The number of local blocks may differ between processes.
  void syrk_by_columns(int local_blocks, int width, const Read_Piece &read,
                       int num_bits = max_bits);

  // Sum the local upper triangles over all processes. read(first, count)
  // supplies one range in writable storage, lasting until the next call.
  // False on all processes for a nonpositive diagonal or too large an entry.
  using Read_Upper = std::function<Array_View<Fixed_Float<L>>(int, int)>;
  [[nodiscard]] bool
  set_upper(int width, const Read_Upper &read, int num_bits = max_bits);

  // After one of the above: Q = R^T R. False on every process if Q isn't
  // positive definite at this precision
  [[nodiscard]] bool cholesky();

  // rhs, N x k: in, this process's part of the right-hand sides (the parts are
  // added); out, Q^{-1} of the sum, in full on every process.
  // Return the sum of the squared Q-norms of the solution columns.
  Fixed_Float<L> solve(const Array_View<Fixed_Float<L>> &rhs) const;

  // The squared ratio of the largest and the smallest diagonal entry of Q's
  // Cholesky factor
  [[nodiscard]] Fixed_Float<L> condition_number() const;

  // As many whole digits as Fixed_Float<L> holds
  static constexpr int max_bits = 64 * L / digit_bits * digit_bits;
  [[nodiscard]] int num_bits() const { return basis.num_bits; }
  // After cholesky(): estimate the loss of bits from the trace of the
  // inverse of the scaled Q, using one triangular solve. Collective.
  [[nodiscard]] int lost_bits() const;

private:
  uint64_t factorizations = 0;
  Process_Sum<L> process_sum;
  MPI_Comm communicator;
  Tile_Layout layout;
  Residue_Basis basis;
  void set_num_bits(int num_bits);
  [[nodiscard]] bool set_upper_range(Tile_Cholesky<L> &Q, int first,
                                     const Array_View<Fixed_Float<L>> &local_Q,
                                     const std::vector<double> &unit);
  // Before cholesky() the first, after it the second
  std::unique_ptr<Tile_Cholesky<L>> unfactored_Q, factored_Q;
  // Column j of P is divided by 2^exponents[j], so that its norm is below 1.
  // Q_jj is the square of the norm
  std::vector<int> exponents;

  // x := R^{-T} x if transposed, else R^{-1} x. Each part of x is read at the
  // owner of its diagonal tile and is there after; the other processes have
  // zeros in its place then
  void triangular_solve(Orientation orientation,
                        const Array_View<Fixed_Float<L>> &x) const;
};
}
