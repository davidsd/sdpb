// S_pq = Tr(F_p A F_q B) for many sparse symmetric matrices F_p and two dense
// positive definite matrices A and B
#pragma once

#include "sdpb/matrix/Cholesky_Factor.hxx"
#include "sdpb/matrix/kernels/residue_product.hxx"

#include <vector>

namespace Sdpb::kernels
{
// A positive definite matrix A = D A' D as the left factor of products, for a
// diagonal matrix D of powers of two
struct Scaled_Left_Factor
{
  const Residue_Matrix &matrix;                   // A'
  const std::vector<int32_t> &row_exponents;      // log2 of D
  const std::vector<int32_t> &log2_sqrt_diagonal; // log2 of sqrt(A_ii)
};

// S(order[p], order[q]) += Tr(F_p A F_q B), or the entry on the other side of
// the diagonal, whichever is in the upper triangle of S. Each F_p has its
// nonzeros in the upper triangle, each of them once. Reserve capacity rows
// of residues for the nonzeros of the entire block. S holds the last width
// columns of its leading square of order height. The earlier indices precede
// the current ones in order. Compute only the given share of the pairs p, q.
// Each share takes about the same time. Return the largest estimated loss
// in bits relative to sqrt(S_pp S_qq) in this block.
template <int L>
int64_t
add_sparse_traces(const std::vector<const std::vector<Sparse_Entry> *> &F,
                  const std::vector<size_t> &order, const size_t capacity,
                  const Scaled_Left_Factor &A,
                  const Array_View<const Fixed_Float<L>> &B,
                  const Array_View<Fixed_Float<L>> &S, Work_Share share);
}
