#pragma once

#include "sdpb/matrix/Matrix.hxx"

#include <memory>
#include <optional>
#include <vector>

namespace Sdpb
{
// The indices of the matrices that have a nonzero, those with the fewest first
[[nodiscard]] std::vector<size_t>
sparsest_first(const std::vector<std::vector<Sparse_Entry>> &matrices);

// One of count disjoint sets of pairs (p, q) for add_traces_and_estimate_lost_bits().
struct Work_Share
{
  size_t index, count;
};

// A = L L^T for a block A of X or Y, on one process, together with L^-1.
// For the blocks of the Schur complement see Schur_Cholesky_Factor.
class Cholesky_Factor
{
public:
  // Each choice is enough for step_limiting_eigenvalue()
  enum class Prepare
  {
    step_length,           // Y
    solves_and_step_length // X: also residues of L^-1 and A^-1, to multiply by
  };

  Cholesky_Factor();
  // Throws Not_Positive_Definite on a nonpositive pivot
  Cholesky_Factor(const Matrix &A, Prepare prepare);
  ~Cholesky_Factor();
  Cholesky_Factor(Cholesky_Factor &&) noexcept;
  Cholesky_Factor &operator=(Cholesky_Factor &&) noexcept;
  Cholesky_Factor(const Cholesky_Factor &) = delete;
  Cholesky_Factor &operator=(const Cholesky_Factor &) = delete;

  // Lower triangular with zeros above the diagonal
  [[nodiscard]] const Matrix &get_L() const { return L; }
  [[nodiscard]] const Matrix &get_L_inverse() const { return L_inverse; }

  // B := L^-1 B
  void lower_triangular_solve(Matrix &B) const;
  // B := A^-1 B. Needs Prepare::solves_and_step_length
  void cholesky_solve(Matrix &B) const;
  // S_pq += Tr(F_p A^-1 F_q B) for p <= q, where B is positive definite and
  // each F_p symmetric. F_p is given by the nonzeros of its upper triangle,
  // each of them once. S may hold just the last Width() columns of the
  // leading Height() by Height() square. Only the upper triangle is changed.
  // To share the work, share.count calls add disjoint sets of S_pq.
  // Needs Prepare::solves_and_step_length. Use at least bits for the
  // products (up to full precision). Return the estimated bits lost to
  // cancellation on the diagonal, before adding the block to S.
  int64_t add_traces_and_estimate_lost_bits(
    const std::vector<std::vector<Sparse_Entry>> &F, const Matrix &B,
    Matrix_View S, Work_Share share = {0, 1},
    std::optional<int64_t> bits = std::nullopt) const;
  // The smallest eigenvalue lambda of L^-1 dM L^-T for M = L L^T, if it limits
  // the step length min(-gamma / lambda, 1), i.e. if lambda <= -gamma. None
  // if the step is full. The relative error of the step length is at most
  // 1e-10. If the estimate is too close to -gamma to decide, the step is full
  // only if dM + gamma M has a Cholesky factor at working precision.
  [[nodiscard]] std::optional<BigFloat>
  step_limiting_eigenvalue(const Matrix &M, const Matrix &dM,
                           const BigFloat &gamma) const;

private:
  friend size_t get_heap_allocated_bytes(const Cholesky_Factor &);
  Matrix L, L_inverse;
  struct Solves;
  std::unique_ptr<Solves> solves;
};

size_t get_heap_allocated_bytes(const Cholesky_Factor &factor);
}
