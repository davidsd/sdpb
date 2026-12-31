#pragma once

#include "sdpb/matrix/Matrix.hxx"

namespace Sdpb
{
class Schur_Cholesky_Factor;
namespace kernels
{
template <int L> struct P_Block;
}

// A block of the free variable matrix B or of P = L^-1 B on one process.
// Reorder B's rows to put zeros first. A lower triangular solve preserves
// the leading zeros in each column, so P uses the same storage pattern.
class Staircase_Matrix
{
public:
  Staircase_Matrix() = default;
  explicit Staircase_Matrix(const Matrix &B);

  [[nodiscard]] int64_t Height() const { return height; }
  [[nodiscard]] int64_t Width() const { return width; }
  Staircase_Matrix &operator*=(const BigFloat &c);
  // y += |op(B)| |x|, entrywise magnitudes, in original row order.
  void add_absolute_product(Orientation orientation, const Matrix &x,
                            Matrix &y) const;

  // Original row at each position in the factor. Empty for P, which
  // is used in the factor's order throughout.
  [[nodiscard]] const std::vector<int64_t> &row_order() const { return order; }
  [[nodiscard]] size_t AllocatedMemory() const;

private:
  friend class Q_Cholesky;
  // For Q. Borrow the entries of P, stored columns in increasing global
  // order. Missing columns and entries before first_row are zero.
  template <int L> [[nodiscard]] kernels::P_Block<L> view() const;

  friend size_t get_heap_allocated_bytes(const Staircase_Matrix &);
  friend class Schur_Cholesky_Factor;
  friend void Gemv(Orientation, const BigFloat &, const Staircase_Matrix &,
                   const Matrix &, const BigFloat &, Matrix &);

  int64_t height = 0, width = 0;
  std::vector<int64_t> order;
  std::vector<int> columns, first_row;
  std::vector<size_t> start, by_first_row;
  Matrix entries;
  void allocate();
  [[nodiscard]] Staircase_Matrix with_same_stairs() const;
};

// y := alpha op(A) x + beta y, in original order for B and factor order for P.
// x and y can have several columns. That costs less than one product for each.
void Gemv(Orientation orientation, const BigFloat &alpha,
          const Staircase_Matrix &A, const Matrix &x, const BigFloat &beta,
          Matrix &y);
// Includes the index arrays. No residues are kept.
size_t get_heap_allocated_bytes(const Staircase_Matrix &A);
}
