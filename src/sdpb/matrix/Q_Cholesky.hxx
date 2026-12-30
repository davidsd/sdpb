#pragma once

#include "sdpb/sdpb_util/mpi.hxx"

#include <cstdint>
#include <memory>
#include <vector>

namespace Sdpb
{
class Matrix;
class Staircase_Matrix;

// Q = sum_j P_j^T P_j couples the blocks in the Schur complement
// equation. P_j = L_j^{-1} B_j is a block of schur_off_diagonal.
// Q passes straight from syrk() to cholesky(), as residues: its entries are
// never written out as multiple-precision numbers.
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
// and destruction. With several processes, one thread of each handles the
// messages, beside those that compute. It needs MPI_THREAD_SERIALIZED.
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

  // The Cholesky decomposition of Q, once after syrk().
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
