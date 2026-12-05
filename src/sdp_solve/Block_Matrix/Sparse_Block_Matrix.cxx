#include "Sparse_Block_Matrix.hxx"

#include "sdpb_util/assert.hxx"

#include <limits>

Sparse_Block_Matrix::Sparse_Block_Matrix(
  const El::DistMatrix<El::BigFloat> &dense)
    : height(dense.Height()),
      width(dense.Width()),
      local_height(dense.LocalHeight()),
      local_width(dense.LocalWidth()),
      col_align(dense.ColAlign()),
      row_align(dense.RowAlign())
{
  ASSERT(local_height <= std::numeric_limits<int32_t>::max(),
         DEBUG_STRING(local_height));
  const El::BigFloat zero(0);
  const auto &local = dense.LockedMatrix();

  size_t num_nonzeros = 0;
  for(El::Int jLoc = 0; jLoc < local_width; ++jLoc)
    for(El::Int iLoc = 0; iLoc < local_height; ++iLoc)
      if(local.CRef(iLoc, jLoc) != zero)
        ++num_nonzeros;

  auto columns = std::make_shared<Columns>();
  auto &[col_start, rows, values] = *columns;
  col_start.reserve(local_width + 1);
  rows.reserve(num_nonzeros);
  values.resize(num_nonzeros);
  El::BigFloat stored;
  col_start.push_back(0);
  for(El::Int jLoc = 0; jLoc < local_width; ++jLoc)
    {
      for(El::Int iLoc = 0; iLoc < local_height; ++iLoc)
        {
          const auto &value = local.CRef(iLoc, jLoc);
          if(value != zero)
            {
              rows.push_back(iLoc);
              stored = value;
              values.store(rows.size() - 1, stored.gmp_float.get_mpf_t());
            }
        }
      col_start.push_back(rows.size());
    }
  entries = std::move(columns);
}

std::vector<El::Int>
Sparse_Block_Matrix::nonzero_columns_local(const El::Grid &grid) const
{
  // as El::DistMatrix<T, MC, MR>::RowShift() and RowStride()
  const El::Int stride = grid.MRSize();
  const El::Int shift = El::Shift(grid.MRRank(), row_align, int(stride));
  std::vector<El::Int> columns;
  for(El::Int jLoc = 0; jLoc < local_width; ++jLoc)
    if(entries->col_start.at(jLoc + 1) > entries->col_start.at(jLoc))
      columns.push_back(shift + jLoc * stride);
  return columns;
}

const El::DistMatrix<El::BigFloat> &
Sparse_Block_Matrix::read(Flat_Matrix_Workspace &workspace,
                          const El::Grid &grid, bool absolute) const
{
  El::DistMatrix<El::BigFloat> layout(grid);
  layout.Align(col_align, row_align);
  return workspace.read_sparse(layout, height, width, [&](auto set) {
    if(!entries)
      return;
    const auto &[col_start, rows, values] = *entries;
    for(El::Int j = 0; j < local_width; ++j)
      for(size_t k = col_start[j]; k < col_start[j + 1]; ++k)
        {
          auto v = values.view(k);
          if(absolute)
            v._mp_size = std::abs(v._mp_size);
          set(rows[k], j, v);
        }
  });
}

void Sparse_Block_Matrix::initialize_rhs(Flat_Block &W,
                                         const El::Grid &grid,
                                         mp_limb_t *shared_records) const
{
  El::DistMatrix<El::BigFloat> layout(grid);
  layout.Align(col_align, row_align);
  std::vector<char> support(width, 0);
  if(entries)
    for(auto j : nonzero_columns_local(grid))
      support[j] = 1;
  if(grid.Size() > 1)
    MPI_Allreduce(MPI_IN_PLACE, support.data(), width, MPI_CHAR, MPI_MAX,
                  grid.Comm().comm);
  W.zeros(layout, height, width, &support, shared_records);
  if(!entries)
    return;
  const auto &[col_start, rows, values] = *entries;
  for(El::Int j = 0; j < local_width; ++j)
    for(size_t k = col_start[j]; k < col_start[j + 1]; ++k)
      W.update(rows[k], j, [&](mpf_ptr dst) {
        const auto source = values.view(k);
        mpf_set(dst, &source);
      });
}

void Sparse_Block_Matrix::to_dense(El::DistMatrix<El::BigFloat> &dense) const
{
  // As El's Copy into a new DistMatrix: unconstrained alignment, root 0
  dense.Empty();
  dense.AlignCols(col_align, false);
  dense.AlignRows(row_align, false);
  dense.Resize(height, width);
  ASSERT_EQUAL(dense.LocalHeight(), local_height);
  ASSERT_EQUAL(dense.LocalWidth(), local_width);
  El::Zero(dense);
  auto &local = dense.Matrix();
  if(!entries)
    return;
  const auto &[col_start, rows, values] = *entries;
  for(El::Int jLoc = 0; jLoc < local_width; ++jLoc)
    for(size_t k = col_start[jLoc]; k < col_start[jLoc + 1]; ++k)
      values.set(k, local.Ref(rows[k], jLoc));
}

// B^T x and B v on the stored nonzeros (Sparse_Block_Matrix.hxx).
// Each function below is El's algorithm for the dense block (the file and
// function are named at each one), step by step, with El's local product
// replaced by the loop over the nonzeros. El's generic BigFloat kernels
// (core/imports/blas/Gemv.hpp, Gemm.hpp) accumulate every output entry over
// the inner index in increasing order, as gamma = A(i,l); gamma *= s(l);
// out(i) += gamma. The loops below make the same calls in the same order
// and leave out the terms whose A(i,l) is zero: those are 0 * s(l) = 0 and
// out(i) + 0 = out(i) exactly in GMP's mpf, so every output is bitwise the
// dense one.
namespace
{
  using BF = El::BigFloat;

  // Multiply directly from a compressed value. Both the old scalar
  // assignment and the multiplication use the same GMP working precision.
  void multiply_entry(const Flat_Values &values, size_t k, bool absolute,
                      const BF &scale, BF &product)
  {
    auto entry = values.view(k);
    if(absolute)
      entry._mp_size = std::abs(entry._mp_size);
    mpf_mul(product.gmp_float.get_mpf_t(), &entry, scale.gmp_float.get_mpf_t());
  }

  // A 0 x 0 DistMatrix with B's grid and alignments: what AlignWith(A)
  // reads from the dense block (as to_dense: unconstrained, root 0)
  El::DistMatrix<BF> shape_of(const Sparse_Block_Matrix &S, const El::Grid &g)
  {
    El::DistMatrix<BF> A(g);
    A.AlignCols(S.col_align, false);
    A.AlignRows(S.row_align, false);
    return A;
  }
}

void Sparse_Block_Matrix::gemv_transpose(const BF &alpha,
                                         const El::DistMatrix<BF> &x,
                                         const BF &beta, El::DistMatrix<BF> &y,
                                         const El::Grid &g,
                                         bool absolute) const
{
  ASSERT(x.Width() == 1 && y.Width() == 1, DEBUG_STRING(x.Width()),
         DEBUG_STRING(y.Width()));
  ASSERT_EQUAL(x.Height(), height);
  ASSERT_EQUAL(y.Height(), width);
  if(!entries)
    return; // default-constructed 0 x 0 block
  const auto &[col_start, rows, values] = *entries;
  const auto A = shape_of(*this, g);
  // blas_like/level2/Gemv/Transpose.hpp, x.Width() == 1 && y.Width() == 1
  // (A and y are [MC,MR] already, so El's proxies are the matrices)
  El::Scale(beta, y);
  El::DistMatrix<BF, El::MC, El::STAR> x_MC_STAR(g);
  x_MC_STAR.AlignWith(A);
  x_MC_STAR = x;
  El::DistMatrix<BF, El::MR, El::STAR> z_MR_STAR(g);
  z_MR_STAR.AlignWith(A);
  z_MR_STAR.Resize(width, 1);
  El::Zero(z_MR_STAR);
  // LocalGemv(TRANSPOSE, alpha, A, x_MC_STAR, 0, z_MR_STAR): blas::Gemv
  // 'T' (m = local height, n = local width); z is zero already, which is
  // what its Scal(n, 0, y) leaves
  ASSERT_EQUAL(x_MC_STAR.LocalHeight(), local_height);
  ASSERT_EQUAL(z_MR_STAR.LocalHeight(), local_width);
  if(local_height != 0 && local_width != 0)
    {
      const auto &xl = x_MC_STAR.LockedMatrix();
      auto &zl = z_MR_STAR.Matrix();
      std::vector<BF> x_alpha(local_height);
      for(El::Int j = 0; j < local_height; ++j)
        {
          x_alpha[j] = xl.CRef(j, 0);
          x_alpha[j] *= alpha;
        }
      BF gamma;
      for(El::Int i = 0; i < local_width; ++i)
        {
          BF &zi = zl.Ref(i, 0);
          for(size_t k = col_start[i]; k < col_start[i + 1]; ++k)
            {
              multiply_entry(values, k, absolute, x_alpha[rows[k]], gamma);
              zi += gamma;
            }
        }
    }
  El::DistMatrix<BF, El::MR, El::MC> z_MR_MC(g);
  z_MR_MC.AlignWith(y);
  El::Contract(z_MR_STAR, z_MR_MC);
  El::Axpy(BF(1), z_MR_MC, y);
}

void Sparse_Block_Matrix::gemm_vector(const BF &alpha,
                                      const El::DistMatrix<BF> &v,
                                      const BF &beta, El::DistMatrix<BF> &C,
                                      const El::Grid &g, bool absolute) const
{
  ASSERT(v.Width() == 1 && C.Width() == 1, DEBUG_STRING(v.Width()),
         DEBUG_STRING(C.Width()));
  ASSERT_EQUAL(v.Height(), width);
  ASSERT_EQUAL(C.Height(), height);
  // blas_like/level3/Gemm.cpp, Gemm(NORMAL, NORMAL, ...): C *= beta, then
  // gemm::SUMMA_NN (Gemm/NN.hpp) with GEMM_DEFAULT
  C *= beta;
  if(!entries)
    return;
  const auto &[col_start, rows, values] = *entries;
  const El::Int m = C.Height(), n = C.Width(), sumDim = width;
  const double weightTowardsC = 2., weightAwayFromDot = 10.;
  const El::Int blockSizeDot = 2000;
  if(weightAwayFromDot * m <= sumDim && weightAwayFromDot * n <= sumDim)
    {
      // A VC dot on process t uses columns j with j mod grid.Size()
      // fixed. Such columns all have the same MC,MR process-column
      // owner. Form its sums on the native row owners, in increasing j,
      // then redistribute only the finished vector for each residue.
      const auto A = shape_of(*this, g);
      const El::DistMatrix<BF, El::STAR, El::VC> vc_shape(A);
      const El::DistMatrix<BF, El::STAR, El::STAR> full_v(v);
      const int groups = g.Size();
      const int row_shift = A.ColShift();
      for(El::Int first = 0; first < m; first += blockSizeDot)
        {
          const El::Int count = std::min(blockSizeDot, m - first);
          El::DistMatrix<BF> partial(g);
          partial.AlignCols((col_align + first) % A.ColStride());
          partial.AlignRows(row_align);
          El::Zeros(partial, count, groups);
          BF gamma, delta;
          for(El::Int l = 0; l < local_width; ++l)
            {
              const El::Int j = A.RowShift() + l * A.RowStride();
              const auto column = partial.LocalCol(j % groups);
              gamma = alpha;
              gamma *= full_v.GetLocalCRef(j, 0);
              for(size_t k = col_start[l]; k < col_start[l + 1]; ++k)
                {
                  const El::Int i = row_shift + rows[k] * A.ColStride();
                  if(i < first || i >= first + count)
                    continue;
                  multiply_entry(values, k, absolute, gamma, delta);
                  partial.Matrix().Ref(partial.LocalRow(i - first), column)
                    += delta;
                }
            }
          El::DistMatrix<BF, El::STAR, El::VC> dots(g);
          dots.AlignRows(vc_shape.RowAlign());
          dots = partial;
          El::DistMatrix<BF, El::STAR, El::STAR> contribution(g);
          contribution.LockedAttach(count, 1, g, 0, 0, dots.LockedBuffer(),
                                    dots.LDim());
          auto C1 = C(El::IR(first, first + count), El::ALL);
          El::AxpyContract(BF(1), contribution, C1);
        }
    }
  else if(n <= m && weightTowardsC * n <= sumDim && !(m <= n && weightTowardsC * m <= sumDim))
    {
      // SUMMA_NNA(alpha, A, B, C)
      const auto A = shape_of(*this, g);
      const El::Int bsize = El::Blocksize();
      El::DistMatrix<BF, El::VR, El::STAR> B1_VR_STAR(g);
      El::DistMatrix<BF, El::STAR, El::MR> B1Trans_STAR_MR(g);
      El::DistMatrix<BF, El::MC, El::STAR> D1_MC_STAR(g);
      B1_VR_STAR.AlignWith(A);
      B1Trans_STAR_MR.AlignWith(A);
      D1_MC_STAR.AlignWith(A);
      for(El::Int k = 0; k < n; k += bsize)
        {
          const El::Int nb = El::Min(bsize, n - k);
          auto B1 = v(El::ALL, El::IR(k, k + nb));
          auto C1 = C(El::ALL, El::IR(k, k + nb));
          B1_VR_STAR = B1;
          El::Transpose(B1_VR_STAR, B1Trans_STAR_MR);
          // LocalGemm(NORMAL, TRANSPOSE, alpha, A, B1Trans_STAR_MR,
          // D1_MC_STAR): resized, zeroed, blas::Gemm 'N','T'
          D1_MC_STAR.Resize(height, nb);
          El::Zero(D1_MC_STAR);
          ASSERT_EQUAL(D1_MC_STAR.LocalHeight(), local_height);
          ASSERT_EQUAL(B1Trans_STAR_MR.LocalWidth(), local_width);
          auto &dl = D1_MC_STAR.Matrix();
          const auto &bl = B1Trans_STAR_MR.LockedMatrix();
          BF gamma, delta;
          for(El::Int j = 0; j < nb; ++j)
            for(El::Int l = 0; l < local_width; ++l)
              {
                gamma = alpha;
                gamma *= bl.CRef(j, l);
                for(size_t q = col_start[l]; q < col_start[l + 1]; ++q)
                  {
                    multiply_entry(values, q, absolute, gamma, delta);
                    dl.Ref(rows[q], j) += delta;
                  }
              }
          El::AxpyContract(BF(1), D1_MC_STAR, C1);
        }
    }
  else
    {
      // SUMMA_NNB / SUMMA_NNC (a block of height 1, or N < 2): the dense
      // block through El
      Flat_Matrix_Workspace workspace;
      El::Gemm(El::NORMAL, El::NORMAL, alpha, read(workspace, g, absolute), v,
               BF(1), C);
    }
}
