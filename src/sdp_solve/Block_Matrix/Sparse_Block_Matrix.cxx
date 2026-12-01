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

  col_start.reserve(local_width + 1);
  rows.reserve(num_nonzeros);
  values.reserve(num_nonzeros);
  col_start.push_back(0);
  for(El::Int jLoc = 0; jLoc < local_width; ++jLoc)
    {
      for(El::Int iLoc = 0; iLoc < local_height; ++iLoc)
        {
          const auto &value = local.CRef(iLoc, jLoc);
          if(value != zero)
            {
              rows.push_back(iLoc);
              values.push_back(value);
            }
        }
      col_start.push_back(rows.size());
    }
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
  for(El::Int jLoc = 0; jLoc < local_width; ++jLoc)
    for(size_t k = col_start[jLoc]; k < col_start[jLoc + 1]; ++k)
      local.Set(rows[k], jLoc, values[k]);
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
                                         const BF &beta,
                                         El::DistMatrix<BF> &y,
                                         const El::Grid &g) const
{
  ASSERT(x.Width() == 1 && y.Width() == 1, DEBUG_STRING(x.Width()),
         DEBUG_STRING(y.Width()));
  ASSERT_EQUAL(x.Height(), height);
  ASSERT_EQUAL(y.Height(), width);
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
              gamma = values[k];
              gamma *= x_alpha[rows[k]];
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
                                      const El::Grid &g) const
{
  ASSERT(v.Width() == 1 && C.Width() == 1, DEBUG_STRING(v.Width()),
         DEBUG_STRING(C.Width()));
  ASSERT_EQUAL(v.Height(), width);
  ASSERT_EQUAL(C.Height(), height);
  // blas_like/level3/Gemm.cpp, Gemm(NORMAL, NORMAL, ...): C *= beta, then
  // gemm::SUMMA_NN (Gemm/NN.hpp) with GEMM_DEFAULT
  C *= beta;
  const El::Int m = C.Height(), n = C.Width(), sumDim = width;
  const double weightTowardsC = 2., weightAwayFromDot = 10.;
  const El::Int blockSizeDot = 2000;
  if(weightAwayFromDot * m <= sumDim && weightAwayFromDot * n <= sumDim)
    {
      // SUMMA_NNDot(alpha, A, B, C, 2000): A read as [STAR,VC]
      if(!star_vc)
        {
          auto s = std::make_shared<Star_VC>();
          if(g.Size() == 1)
            {
              // one rank: [STAR,VC]'s local part is [MC,MR]'s, the whole
              // block in the same order
              s->row_align = 0;
              s->local_width = local_width;
            }
          else
            {
              El::DistMatrix<BF> dense(g);
              to_dense(dense);
              El::DistMatrixReadProxy<BF, BF, El::STAR, El::VC> AProx(dense);
              const auto &Avc = AProx.GetLocked();
              s->row_align = Avc.RowAlign();
              s->local_width = Avc.LocalWidth();
              const auto &loc = Avc.LockedMatrix();
              const BF zero(0);
              s->col_start.push_back(0);
              for(El::Int j = 0; j < Avc.LocalWidth(); ++j)
                {
                  for(El::Int i = 0; i < Avc.LocalHeight(); ++i)
                    if(loc.CRef(i, j) != zero)
                      {
                        s->rows.push_back(i);
                        s->values.push_back(loc.CRef(i, j));
                      }
                  s->col_start.push_back(s->rows.size());
                }
            }
          star_vc = s;
        }
      const bool own = g.Size() == 1;
      const auto &cs = own ? col_start : star_vc->col_start;
      const auto &rs = own ? rows : star_vc->rows;
      const auto &vs = own ? values : star_vc->values;
      El::ElementalProxyCtrl BCtrl;
      BCtrl.colConstrain = true;
      BCtrl.colAlign = star_vc->row_align;
      El::DistMatrixReadProxy<BF, BF, El::VC, El::STAR> BProx(v, BCtrl);
      const auto &B = BProx.GetLocked();
      ASSERT_EQUAL(B.LocalHeight(), star_vc->local_width);
      El::DistMatrix<BF, El::STAR, El::STAR> C11_STAR_STAR(g);
      for(El::Int kOuter = 0; kOuter < m; kOuter += blockSizeDot)
        {
          const El::Int nbOuter = El::Min(blockSizeDot, m - kOuter);
          for(El::Int kInner = 0; kInner < n; kInner += blockSizeDot)
            {
              const El::Int nbInner = El::Min(blockSizeDot, n - kInner);
              auto C11 = C(El::IR(kOuter, kOuter + nbOuter),
                           El::IR(kInner, kInner + nbInner));
              // LocalGemm(NORMAL, NORMAL, alpha, A1, B1, C11_STAR_STAR):
              // resized, zeroed, then blas::Gemm 'N','N' (C := alpha A B,
              // A1 = rows kOuter.. of A, B1 = column kInner of B)
              C11_STAR_STAR.Resize(nbOuter, nbInner);
              El::Zero(C11_STAR_STAR);
              auto &cl = C11_STAR_STAR.Matrix();
              const auto &bl = B.LockedMatrix();
              BF gamma, delta;
              for(El::Int j = 0; j < nbInner; ++j)
                for(El::Int l = 0; l < star_vc->local_width; ++l)
                  {
                    gamma = alpha;
                    gamma *= bl.CRef(l, kInner + j);
                    for(size_t k = cs[l]; k < cs[l + 1]; ++k)
                      {
                        const El::Int i = rs[k];
                        if(i < kOuter || i >= kOuter + nbOuter)
                          continue;
                        delta = vs[k];
                        delta *= gamma;
                        cl.Ref(i - kOuter, j) += delta;
                      }
                  }
              El::AxpyContract(BF(1), C11_STAR_STAR, C11);
            }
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
                    delta = values[q];
                    delta *= gamma;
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
      El::DistMatrix<BF> dense(g);
      to_dense(dense);
      El::Gemm(El::NORMAL, El::NORMAL, alpha, dense, v, BF(1), C);
    }
}
