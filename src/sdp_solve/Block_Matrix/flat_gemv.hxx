#pragma once

#include "Flat_Block_Matrix.hxx"

#include <vector>

// El's distributed Gemv with beta=1 and a flat MC,MR matrix. Keep its
// vector distributions, local BLAS order and reductions on every grid.
namespace flat_gemv
{
  using F = El::BigFloat;
  using Dist = El::DistMatrix<F>;

  inline Dist shape(const Flat_Block &W)
  {
    Dist A(W.Grid());
    A.SetRoot(W.Root());
    A.Align(W.ColAlign(), W.RowAlign());
    return A;
  }

  // The flat entry already has the working precision (including its GMP
  // guard limb). Multiply from it into the same precision as El's temporary.
  inline void add_product(F &sum, __mpf_struct entry, const F &scale, F &tmp)
  {
    mpf_mul(tmp.gmp_float.get_mpf_t(), &entry, scale.gmp_float.get_mpf_t());
    sum += tmp;
  }

  inline void transpose(const Flat_Block &W, const F &alpha, const Dist &x,
                        Dist &y)
  {
    const auto A = shape(W);
    El::DistMatrix<F, El::MC, El::STAR> input(W.Grid());
    input.AlignWith(A);
    input = x;
    El::DistMatrix<F, El::MR, El::STAR> partial(W.Grid());
    partial.AlignWith(A);
    El::Zeros(partial, W.Width(), 1);

    std::vector<F> scaled(W.LocalHeight());
    for(El::Int i = 0; i < W.LocalHeight(); ++i)
      {
        scaled[i] = input.GetLocalCRef(i, 0);
        scaled[i] *= alpha;
      }
    F tmp;
    for(El::Int j = 0; j < W.LocalWidth(); ++j)
      if(W.kept_column(j))
        {
          F &sum = partial.Matrix().Ref(j, 0);
          for(El::Int i = 0; i < W.LocalHeight(); ++i)
            add_product(sum, W.view(i, j), scaled[i], tmp);
        }
    El::DistMatrix<F, El::MR, El::MC> contracted(W.Grid());
    contracted.AlignWith(y);
    El::Contract(partial, contracted);
    El::Axpy(F(1), contracted, y);
  }

  inline void normal(const Flat_Block &W, const F &alpha, const Dist &x,
                     Dist &y)
  {
    const auto A = shape(W);
    El::DistMatrix<F, El::MR, El::STAR> input(W.Grid());
    input.AlignWith(A);
    input = x;
    El::DistMatrix<F, El::MC, El::STAR> partial(W.Grid());
    partial.AlignWith(A);
    El::Zeros(partial, W.Height(), 1);

    F scale, tmp;
    for(El::Int j = 0; j < W.LocalWidth(); ++j)
      if(W.kept_column(j))
        {
          scale = input.GetLocalCRef(j, 0);
          scale *= alpha;
          for(El::Int i = 0; i < W.LocalHeight(); ++i)
            add_product(partial.Matrix().Ref(i, 0), W.view(i, j), scale, tmp);
        }
    El::AxpyContract(F(1), partial, y);
  }
}
