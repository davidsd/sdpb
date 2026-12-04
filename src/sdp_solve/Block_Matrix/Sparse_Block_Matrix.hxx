#pragma once

// Compact storage of one block of the free variable matrix B
// (sdpb: B is always stored this way).
//
// B is 9-44% dense per block on 3d bootstrap SDPs (structural zeros: a
// polynomial matrix element that vanishes for a given column), and every
// zero stored in an El::DistMatrix<El::BigFloat> costs a full BigFloat
// (184 B at 1024 bits). This keeps only the nonzero elements of the
// rank's local part of the [MC,MR] DistMatrix, by local column:
//
//   local column jLoc has its nonzeros at local rows
//   rows[col_start[jLoc] .. col_start[jLoc+1]), with values values[...]
//
// Every operation that needs B densely gets one block back as a
// DistMatrix with the same grid, alignment and values (to_dense), so
// results are bitwise identical to dense storage.

#include <El.hpp>

#include <cstdint>
#include <memory>
#include <vector>

struct Sparse_Block_Matrix
{
  El::Int height = 0, width = 0;
  El::Int local_height = 0, local_width = 0;
  int col_align = 0, row_align = 0;
  std::vector<size_t> col_start;
  std::vector<int32_t> rows;
  std::vector<El::BigFloat> values;

  // SUMMA_NNDot reads B as [STAR,VC] (El's read proxy from [MC,MR]): on a
  // grid of several ranks its local part is another set of entries, kept
  // here once it is first needed (on one rank both are the whole block)
  struct Star_VC
  {
    int row_align = 0;
    El::Int local_width = 0;
    std::vector<size_t> col_start;
    std::vector<int32_t> rows;
    std::vector<El::BigFloat> values;
  };
  mutable std::shared_ptr<const Star_VC> star_vc;

  Sparse_Block_Matrix() = default;
  // Keeps the nonzero elements of dense's local part.
  explicit Sparse_Block_Matrix(const El::DistMatrix<El::BigFloat> &dense);

  // dense := this block, on dense's grid (which must be the grid of the
  // matrix this was made from).
  void to_dense(El::DistMatrix<El::BigFloat> &dense) const;

  // The two products of the solver's rows with B, on the stored
  // nonzeros, with no dense block. Each follows the El algorithm that the
  // dense block would go through (the same redistributions, contractions
  // and scalings, called on El's own functions), and replaces only El's
  // local product (blas::Gemv / blas::Gemm on the rank's local entries) by
  // the same multiply-adds without the zero entries, in the same order: a
  // skipped term is an exact zero, so the result is bitwise the dense one.
  // `grid` is the block's grid.
  //
  // y := alpha B^T x + beta y (El::Gemv(TRANSPOSE, ...), gemv::Transpose),
  // x and y column vectors
  void gemv_transpose(const El::BigFloat &alpha,
                      const El::DistMatrix<El::BigFloat> &x,
                      const El::BigFloat &beta,
                      El::DistMatrix<El::BigFloat> &y,
                      const El::Grid &grid) const;
  // C := alpha B v + beta C (El::Gemm(NORMAL, NORMAL, ...): gemm::SUMMA_NN
  // with its default choice, SUMMA_NNDot or SUMMA_NNA), v and C column
  // vectors
  void gemm_vector(const El::BigFloat &alpha,
                   const El::DistMatrix<El::BigFloat> &v,
                   const El::BigFloat &beta, El::DistMatrix<El::BigFloat> &C,
                   const El::Grid &grid) const;

  size_t num_nonzeros_local() const { return values.size(); }
  // Elements that the dense local matrix would hold
  size_t dense_size_local() const { return local_height * local_width; }
};
