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

#include "Flat_Matrix_Workspace.hxx"
#include <El.hpp>

#include <cstdint>
#include <memory>
#include <vector>

struct Sparse_Block_Matrix
{
  El::Int height = 0, width = 0;
  El::Int local_height = 0, local_width = 0;
  int col_align = 0, row_align = 0;

private:
  // Blocks are replaced as a unit. A frame snapshot can therefore share
  // both the values and the compressed-column indices with the live SDP.
  struct Columns
  {
    std::vector<size_t> col_start;
    std::vector<int32_t> rows;
    Flat_Values values;
  };
  std::shared_ptr<const Columns> entries;

public:
  Sparse_Block_Matrix() = default;
  // Keeps the nonzero elements of dense's local part.
  explicit Sparse_Block_Matrix(const El::DistMatrix<El::BigFloat> &dense);

  // dense := this block, on dense's grid (which must be the grid of the
  // matrix this was made from).
  void to_dense(El::DistMatrix<El::BigFloat> &dense) const;

  // The global columns in which this rank's local part has a nonzero
  // (`grid` the block's grid; [MC,MR]: local column jLoc is global column
  // RowShift + jLoc RowStride), in increasing order.
  std::vector<El::Int> nonzero_columns_local(const El::Grid &grid) const;

  const El::DistMatrix<El::BigFloat> &
  read(Flat_Matrix_Workspace &workspace, const El::Grid &grid, bool absolute = false) const;

  // Initial RHS of L W = B. Columns zero on the entire process grid
  // stay zero under the triangular solve.
  // shared_records: W's records are those (Flat_Block::zeros)
  void initialize_rhs(Flat_Block &W, const El::Grid &grid,
                      mp_limb_t *shared_records = nullptr) const;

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
                      const El::Grid &grid, bool absolute = false) const;
  // C := alpha B v + beta C (El::Gemm(NORMAL, NORMAL, ...): gemm::SUMMA_NN
  // with its default choice, SUMMA_NNDot or SUMMA_NNA), v and C column
  // vectors
  void gemm_vector(const El::BigFloat &alpha,
                   const El::DistMatrix<El::BigFloat> &v,
                   const El::BigFloat &beta, El::DistMatrix<El::BigFloat> &C,
                   const El::Grid &grid, bool absolute = false) const;

  size_t num_nonzeros_local() const { return entries ? entries->rows.size() : 0; }
  size_t heap_bytes() const
  {
    if(!entries)
      return 0;
    return sizeof(Columns) + entries->values.heap_bytes()
           + entries->col_start.capacity() * sizeof(size_t)
           + entries->rows.capacity() * sizeof(int32_t);
  }
  // Elements that the dense local matrix would hold
  size_t dense_size_local() const { return local_height * local_width; }
};
