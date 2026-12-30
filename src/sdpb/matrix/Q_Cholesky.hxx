#pragma once

#include "sdpb/sdpb_util/mpi.hxx"

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <vector>

namespace Sdpb
{
class Matrix;
class Matrix_View;
class Staircase_Matrix;

// Q = sum_j P_j^T P_j couples the blocks in the Schur complement
// equation. P_j = L_j^{-1} B_j is a block of schur_off_diagonal.
// Q passes straight from syrk() to cholesky(), as residues: its entries are
// never written out as multiple-precision numbers. If they are known already,
// set_upper() takes them.
// With the same P blocks and word count L, the factor has the same
// bits on every distribution. Products use whole digits of 24 bits after
// scaling: floor(64 L / 24) of them (312 bits for 5 words).
//
// Each process keeps its share of the upper triangle of the factor
// (64 by 64 tiles, with inverse diagonals) until the next syrk().
// During formation a process holds the residues of its tiles of Q (four
// bytes per prime per entry), two batches of residues of local P (about
// the size of P), stacked small blocks and message buffers.
//
// All operations except Height() are collective, including construction
// and destruction. On several processes the message thread needs MPI_THREAD_SERIALIZED.
// No other thread may call MPI during these operations.
class Q_Cholesky
{
public:
  // N is the number of columns of every block of P.
  Q_Cholesky(int64_t N, const mpi::Comm &comm);
  ~Q_Cholesky();
  Q_Cholesky(const Q_Cholesky &) = delete;
  Q_Cholesky &operator=(const Q_Cholesky &) = delete;
  Q_Cholesky(Q_Cholesky &&) = delete;
  Q_Cholesky &operator=(Q_Cholesky &&) = delete;

  [[nodiscard]] int64_t Height() const { return height; }

  // Q := P^T P. Each process contributes its local blocks, possibly none.
  // The previous Q and its factor are gone, also if this throws because a
  // process supplies an incompatible block.
  void syrk(const std::vector<Staircase_Matrix> &P_blocks);

  // What syrk_by_columns() may hold of P. All ranks use the smallest range
  // width. At most two ranges of one block and their residues are held at
  // once. If a range has all the columns, further blocks are kept from the
  // column norm pass to the product, up to kept_bytes. These and the first
  // block are filled once, the others twice.
  struct P_Memory_Limits
  {
    int64_t columns_per_range;
    size_t kept_bytes;
  };
  // As syrk(), for row blocks that do not fit together in memory.
  // fill(b, first, out) assigns the indicated consecutive columns of local
  // block b, starting at zero-based global column first. The view is only
  // valid during the call. Do not call MPI. Repeated calls for a column
  // must give identical entries, including during the column norm pass.
  using Fill_Columns = std::function<void(size_t, int64_t, Matrix_View)>;
  void
  syrk_by_columns(const std::vector<int64_t> &heights,
                  const P_Memory_Limits &limits, const Fill_Columns &fill);

  // Q := the sum of local_Q (N by N) over all processes, for a Q that is known
  // by its entries. Only the upper triangles are read. Throws
  // Not_Positive_Definite on every process if the diagonal or the size of an
  // entry shows that Q isn't positive definite.
  void set_upper(Matrix local_Q);

  // As set_upper(), taking a range of columns at a time. fill(S) writes
  // this process's part of the last S.Width() columns of the leading
  // S.Height() by S.Height() square. The view lasts only for that call.
  // Do not call MPI in fill. All processes take the fewest ranges
  // that fit the smallest requested width, in whole tiles (at least
  // one), from left to right.
  using Fill_Upper = std::function<void(Matrix_View)>;
  void set_upper_by_columns(int64_t columns_per_range, const Fill_Upper &fill);

  // The Cholesky decomposition of Q, once after one of the above.
  // Throws Not_Positive_Definite on every process if a pivot is too small to
  // resolve at this precision, or the factor has an entry or a column too large
  // for a positive definite Q. (An indefinite Q passes if it differs from a
  // positive definite one by no more than rounding.)
  void cholesky();

  // After cholesky(): Q^{-1} times the sum of local_contribution (N by k) over
  // all processes, on every process. So a term that all processes know must be
  // in the contribution of only one of them. The order of summation depends on
  // the distribution. All processes must supply the same number of columns.
  [[nodiscard]] Matrix solve(const Matrix &local_contribution) const;

  // SDPB's estimate after cholesky(), the squared ratio of the largest
  // and smallest diagonal entries of the unscaled Cholesky factor.
  [[nodiscard]] BigFloat condition_number() const;

private:
  const int64_t height;
  struct Abstract_System;
  template <int L> struct System;
  std::unique_ptr<Abstract_System> system;
};
}
