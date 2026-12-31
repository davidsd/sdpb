#pragma once

#include "sdpb/matrix/Residues_Of.hxx"

#include "sdpb/sdpb_util/mpi.hxx"

#include <cstdint>
#include <memory>
#include <vector>

namespace Sdpb
{
namespace kernels
{
struct Matrix_Access;
}
enum class Orientation
{
  NORMAL,
  TRANSPOSE
};
enum class UpperOrLower
{
  UPPER,
  LOWER
};
class Matrix_View;
class Const_Matrix_View;

// A dense matrix on one process, shared by its threads. The sign, exponent
// and num_words() 64-bit words of each entry lie together in column order.
// The precision is fixed for the process. Only the operations below dispatch
// on the number of words. Single numbers still use BigFloat.
class Matrix
{
public:
  Matrix();
  // Entries must be assigned before they are read.
  Matrix(int64_t height, int64_t width);
  ~Matrix();
  Matrix(const Matrix &other);
  Matrix(Matrix &&other) noexcept;
  Matrix &operator=(const Matrix &other);
  Matrix &operator=(Matrix &&other) noexcept;

  [[nodiscard]] int64_t Height() const;
  [[nodiscard]] int64_t Width() const;
  [[nodiscard]] int num_words() const;
  // Number of entries, excluding any residues.
  [[nodiscard]] size_t AllocatedMemory() const;
  [[nodiscard]] BigFloat Get(int64_t row, int64_t column) const;
  // Rounds to the precision that value has already, so set that first. For a
  // lossless checkpoint, provide 64 * (num_words() - 1) bits. GMP supplies the
  // extra leading word.
  void Get(int64_t row, int64_t column, BigFloat &value) const;
  // Truncate the mantissa toward zero at num_words() words.
  void Set(int64_t row, int64_t column, const BigFloat &value);

  Matrix &operator+=(const Matrix &other);
  Matrix &operator-=(const Matrix &other);
  Matrix &operator*=(const BigFloat &c);

  // Compute the residues for products once, and use them again: those of the
  // rows for A B and B A^T, those of the columns for A^T B and B A. Each of
  // the two costs one float per prime per entry, plus row or column scales.
  // Call this before parallel reads. Any write, even through an older view,
  // discards the residues. Concurrent writes must be to disjoint entries.
  // A product with the whole matrix (even a view) uses them. A copy starts
  // without them.
  void keep_residues(Residues_Of vectors);

private:
  friend class Const_Matrix_View;
  friend class Matrix_View;
  friend size_t get_heap_allocated_bytes(const Matrix &);
  struct Storage;
  std::unique_ptr<Storage> storage;
  friend struct kernels::Matrix_Access;
};

// Borrowed rectangles in an owner. Moving the owner preserves them.
// Replacing or destroying the owner ends the borrow.
// Converting an owner to a view never copies entries.
// Use Copy to put them in another matrix. Only Copy accepts shifted
// overlap. Entrywise operations also allow identical input and output
// views. ColumnDots requires disjoint output.
class Const_Matrix_View
{
public:
  Const_Matrix_View(const Matrix &A);
  Const_Matrix_View(const Matrix &&) = delete;
  Const_Matrix_View(const Matrix_View &A);
  [[nodiscard]] int64_t Height() const { return height; }
  [[nodiscard]] int64_t Width() const { return width; }
  [[nodiscard]] int num_words() const;
  [[nodiscard]] BigFloat Get(int64_t i, int64_t j) const;

private:
  friend struct kernels::Matrix_Access;
  friend class Matrix_View;
  friend Const_Matrix_View
    LockedView(Const_Matrix_View, int64_t, int64_t, int64_t, int64_t);
  const Matrix::Storage *owner;
  int64_t row = 0, column = 0, height, width;
};

class Matrix_View
{
public:
  Matrix_View(Matrix &A);
  [[nodiscard]] int64_t Height() const { return rectangle.Height(); }
  [[nodiscard]] int64_t Width() const { return rectangle.Width(); }
  [[nodiscard]] int num_words() const;
  [[nodiscard]] BigFloat Get(int64_t i, int64_t j) const;
  // Truncate the mantissa toward zero at num_words() words.
  void Set(int64_t i, int64_t j, const BigFloat &value);
  Matrix_View &operator-=(Const_Matrix_View other);

private:
  friend struct kernels::Matrix_Access;
  friend class Const_Matrix_View;
  friend Matrix_View View(Matrix_View, int64_t, int64_t, int64_t, int64_t);
  Matrix::Storage *owner;
  Const_Matrix_View rectangle;
};

// The height by width rectangle starting at (row, column), relative to A.
Matrix_View View(Matrix_View A, int64_t row, int64_t column, int64_t height,
                 int64_t width);
Const_Matrix_View LockedView(Const_Matrix_View A, int64_t row, int64_t column,
                             int64_t height, int64_t width);
// Source and destination have equal dimensions. Overlap is allowed.
void Copy(Const_Matrix_View A, Matrix_View B);

// Includes kept residues, unlike AllocatedMemory().
size_t get_heap_allocated_bytes(const Matrix &A);

void Zero(Matrix_View A);
void ShiftDiagonal(Matrix_View A, const BigFloat &c);
// A := (A + A^T) / 2
void Symmetrize(Matrix_View A);
// Copy one triangle of a square matrix into the other.
void MakeSymmetric(UpperOrLower uplo, Matrix_View A);
// Entrywise absolute values for sums of magnitudes in rounding checks.
void EntrywiseAbs(Matrix_View A);
BigFloat MaxAbs(Const_Matrix_View A);
BigFloat Trace(Const_Matrix_View A);
Matrix GetDiagonal(Const_Matrix_View A);
// sum_ij A_ij B_ij
BigFloat Dotu(Const_Matrix_View A, Const_Matrix_View B);
// Local sum in block order. With no blocks return a column of zeros.
Matrix Sum(const std::vector<Matrix> &columns, int64_t height);
// Y := Y + alpha X
void Axpy(const BigFloat &alpha, Const_Matrix_View X, Matrix_View Y);
// d_j := sum_i A_ij B_ij
void ColumnDots(Const_Matrix_View A, Const_Matrix_View B, Matrix_View d);
struct Hadamard_Product
{
  Const_Matrix_View left, right;
};
// C_ij := scale sum_t left_t,ij right_t,ij
void SumOfHadamardProducts(const BigFloat &scale,
                           const std::vector<Hadamard_Product> &factors,
                           Matrix_View C);

// C := alpha op(A) op(B) + beta C. Output must not overlap either input.
// An extra word guards each dot product relative to the largest entries
// of its row and column. Cancellation can still cost relative accuracy.
void Gemm(Orientation orientation_A, Orientation orientation_B,
          const BigFloat &alpha, Const_Matrix_View A, Const_Matrix_View B,
          const BigFloat &beta, Matrix_View C);
// As Gemm, but only the uplo triangle of C is computed, for a product that is
// known to be symmetric. The other triangle is unchanged.
void Trrk(UpperOrLower uplo, Orientation orientation_A,
          Orientation orientation_B, const BigFloat &alpha,
          Const_Matrix_View A, Const_Matrix_View B, const BigFloat &beta,
          Matrix_View C);
void Gemv(Orientation orientation_A, const BigFloat &alpha,
          Const_Matrix_View A, Const_Matrix_View x, const BigFloat &beta,
          Matrix_View y);
// One entry of a sparse matrix. Indices start from zero.
struct Sparse_Entry
{
  int64_t row, column;
  BigFloat value;
};
// C := A B for a symmetric A. The list has each nonzero of its upper triangle
// once. Each entry of C is summed with the exponents of its own terms and
// rounded once, so a small entry of A can meet a large row of B.
void SparseSymm(const std::vector<Sparse_Entry> &A, Const_Matrix_View B,
                Matrix_View C);
// C := alpha A diagonal(d) A^T + beta C. Scale each column of A
// separately before the product. With beta zero, C need not be initialized.
void WeightedGram(const BigFloat &alpha, Const_Matrix_View A,
                  Const_Matrix_View d, const BigFloat &beta, Matrix_View C);
// Same, by individual terms when checking feasibility. The error of
// each dot product is then relative to its largest term.
void WeightedGramByTerms(const BigFloat &alpha, Const_Matrix_View A,
                         Const_Matrix_View d, const BigFloat &beta,
                         Matrix_View C);
// d_k -= q_k^T Y q_k, by individual terms, q_k column k of A.
// Y can be a nonsymmetric off-diagonal block. As for the weighted
// products, the output must not overlap either input.
void SubtractQuadraticForms(Const_Matrix_View A, Const_Matrix_View Y,
                            Matrix_View d);
// C := A^T A. Fills both triangles, unlike BLAS's syrk. Output must not overlap A.
void Syrk(Const_Matrix_View A, Matrix_View C);
// b := L^-1 b for one column b and a lower triangular L, by substitution
void lower_triangular_solve(const Matrix &L, Matrix &b);
// (largest / smallest diagonal entry)^2 of a Cholesky factor
BigFloat cholesky_condition_number(const Matrix &L);

// Collective. Replace A by the sum over processes in rank order.
void AllReduce(Matrix &A, const mpi::Comm &comm);
// Collective. Every process gets the matrix of the process root.
void Broadcast(Matrix &A, int root, const mpi::Comm &comm);
}
