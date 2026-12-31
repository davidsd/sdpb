#pragma once

#include "Abstract_Block_Matrix.hxx"
#include "sdpb/matrix/Cholesky_Factor.hxx"
#include "sdpb/matrix/Schur_Cholesky_Factor.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
// A block-diagonal square matrix
//
//   M = Diagonal(M_0, M_1, ..., M_{bMax-1})
//
// where each block M_b is a square-matrix (of possibly different
// sizes).
template <class Derived>
struct Abstract_Block_Diagonal_Matrix : Abstract_Block_Matrix<Derived>
{
  void add_block(const size_t height) override
  {
    this->blocks.emplace_back(height, height);
  }

  // Add a constant c to each diagonal element
  void add_diagonal(const BigFloat &c)
  {
    parallel_for(this->blocks.size(),
                 [&](const size_t b) { ShiftDiagonal(this->blocks[b], c); });
  }
  void symmetrize()
  {
    parallel_for(this->blocks.size(),
                 [&](const size_t b) { Symmetrize(this->blocks[b]); });
  }

  // Collective.
  [[nodiscard]] BigFloat trace() const
  {
    return sum_over_blocks(this->blocks.size(), [&](const size_t b) {
      return Trace(this->blocks[b]);
    });
  }
};

// C := alpha*A*B + beta*C
template <class Derived>
void scale_multiply_add(const BigFloat &alpha,
                        const Abstract_Block_Diagonal_Matrix<Derived> &A,
                        const Abstract_Block_Diagonal_Matrix<Derived> &B,
                        const BigFloat &beta,
                        Abstract_Block_Diagonal_Matrix<Derived> &C)
{
  SDPB_ASSERT_EQUAL(A.blocks.size(), B.blocks.size());
  SDPB_ASSERT_EQUAL(A.blocks.size(), C.blocks.size());
  parallel_for(A.blocks.size(), [&](const size_t block) {
    Gemm(Orientation::NORMAL, Orientation::NORMAL, alpha, A.blocks[block],
         B.blocks[block], beta, C.blocks[block]);
  });
}

// C := A B
template <class Derived>
void multiply(const Abstract_Block_Diagonal_Matrix<Derived> &A,
              const Abstract_Block_Diagonal_Matrix<Derived> &B,
              Abstract_Block_Diagonal_Matrix<Derived> &C)
{
  scale_multiply_add(BigFloat(1), A, B, BigFloat(0), C);
}

// Cholesky factors of the blocks of X or Y
struct Block_Diagonal_Cholesky
{
  std::vector<Cholesky_Factor> blocks;
};
// Cholesky factors of the blocks of the Schur complement
struct Schur_Complement_Cholesky
{
  std::vector<Schur_Cholesky_Factor> blocks;
};

// X := ACholesky^{-T} ACholesky^{-1} X = A^{-1} X
template <class Derived>
void cholesky_solve(const Block_Diagonal_Cholesky &ACholesky,
                    Abstract_Block_Diagonal_Matrix<Derived> &X)
{
  SDPB_ASSERT_EQUAL(ACholesky.blocks.size(), X.blocks.size());
  parallel_for(X.blocks.size(), [&](const size_t b) {
    ACholesky.blocks[b].cholesky_solve(X.blocks[b]);
  });
}

// B := L^{-1} B,
// where L is the result of a previous cholesky factorization.
// Note that this is different from computing the solution to A B == (L L^T) B
template <class Derived_B>
void lower_triangular_solve(const Schur_Complement_Cholesky &L_cholesky,
                            Abstract_Block_Matrix<Derived_B> &B)
{
  SDPB_ASSERT_EQUAL(L_cholesky.blocks.size(), B.blocks.size());
  parallel_for(B.blocks.size(), [&](const size_t block) {
    L_cholesky.blocks[block].lower_triangular_solve(B.blocks[block]);
  });
}

// v := L^{-T} v, where L is lower-triangular
template <class Derived_B>
void lower_triangular_transpose_solve(const Schur_Complement_Cholesky &L,
                                      Abstract_Block_Matrix<Derived_B> &v)
{
  SDPB_ASSERT_EQUAL(L.blocks.size(), v.blocks.size());
  parallel_for(v.blocks.size(), [&](const size_t b) {
    L.blocks[b].lower_triangular_transpose_solve(v.blocks[b]);
  });
}

// Tr(A B), where A and B are symmetric. Collective.
template <class Derived>
BigFloat
frobenius_product_symmetric(const Abstract_Block_Diagonal_Matrix<Derived> &A,
                            const Abstract_Block_Diagonal_Matrix<Derived> &B)
{
  return dotu(A, B);
}

// (X + dX) . (Y + dY), where X, dX, Y, dY are symmetric
// BlockDiagonalMatrices and '.' is the Frobenius product. Collective.
template <class Derived>
BigFloat
frobenius_product_of_sums(const Abstract_Block_Diagonal_Matrix<Derived> &X,
                          const Abstract_Block_Diagonal_Matrix<Derived> &dX,
                          const Abstract_Block_Diagonal_Matrix<Derived> &Y,
                          const Abstract_Block_Diagonal_Matrix<Derived> &dY)
{
  SDPB_ASSERT_EQUAL(X.blocks.size(), dX.blocks.size());
  SDPB_ASSERT_EQUAL(X.blocks.size(), Y.blocks.size());
  SDPB_ASSERT_EQUAL(Y.blocks.size(), dY.blocks.size());
  return sum_over_blocks(X.blocks.size(), [&](const size_t b) {
    Matrix X_dX(X.blocks[b]);
    X_dX += dX.blocks[b];
    Matrix Y_dY(Y.blocks[b]);
    Y_dY += dY.blocks[b];
    return Dotu(X_dX, Y_dY);
  });
}
}
