#pragma once

#include "sdpb/matrix/Matrix.hxx"

#include <memory>
#include <optional>
#include <vector>

namespace Sdpb
{
class Staircase_Matrix;
namespace kernels
{
struct Accurate_Inverse;
}

// S = L L^T for a block S of the Schur complement, on one process. The rows
// of L can be in another order than those of S.
//
// L^-1 B, for the free variable matrix B, is a product with L^-1, which is
// computed with extra words. If too many digits are lost in L^-1, and for a
// single vector, it is a substitution.
class Schur_Cholesky_Factor
{
public:
  Schur_Cholesky_Factor();
  // Throws Not_Positive_Definite on a nonpositive pivot. L's row i is row
  // row_order[i] of S; none: the same order. first_words: the number of words
  // to try first for L^-1, num_inverse_words() of the previous iteration.
  explicit Schur_Cholesky_Factor(const Matrix &S,
                                 std::optional<std::vector<int64_t>> row_order
                                 = std::nullopt,
                                 std::optional<int> first_words
                                 = std::nullopt);
  ~Schur_Cholesky_Factor();
  Schur_Cholesky_Factor(Schur_Cholesky_Factor &&) noexcept;
  Schur_Cholesky_Factor &operator=(Schur_Cholesky_Factor &&) noexcept;
  Schur_Cholesky_Factor(const Schur_Cholesky_Factor &) = delete;
  Schur_Cholesky_Factor &operator=(const Schur_Cholesky_Factor &) = delete;

  // Lower triangular with zeros above the diagonal
  [[nodiscard]] const Matrix &get_L() const { return L; }
  // The number of words that L^-1 needed, if present. It may have been
  // computed with more.
  [[nodiscard]] std::optional<int> num_inverse_words() const;
  // Releases L^-1 once L^-1 B is formed. Vectors don't need it.
  void drop_inverse();

  // b := L^-1 b for one column b, given in S's row order, returned in L's.
  // Both solves with one column are substitutions.
  void lower_triangular_solve(Matrix &b) const;
  // b := L^-T b for one column b, given in L's row order, returned in S's
  void lower_triangular_transpose_solve(Matrix &b) const;
  // L^-1 B, where L has the order B.row_order()
  [[nodiscard]] Staircase_Matrix
  lower_triangular_solve(const Staircase_Matrix &B) const;

private:
  friend size_t get_heap_allocated_bytes(const Schur_Cholesky_Factor &);
  Matrix L;
  std::optional<std::vector<int64_t>> row_order;
  std::unique_ptr<kernels::Accurate_Inverse> inverse;
};

// About the most memory that the constructor holds, in units of the memory of
// S: S in another order, L and L^-1 with extra words, and residues
constexpr int cholesky_memory_ratio = 7;
size_t estimate_bytes_to_factor(const Matrix &S);
// What one thread holds while it computes L^-1 B, if L has this height: some
// columns of B and their residues
size_t estimate_bytes_to_solve(size_t height, size_t element_bytes);
// Includes L^-1 until it is dropped
size_t get_heap_allocated_bytes(const Schur_Cholesky_Factor &factor);
}
