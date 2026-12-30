#pragma once

#include "sdpb/matrix/Cholesky_Factor.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <vector>

namespace Sdpb::Sdpa
{
// One symmetric block of F_i. Only nonzeros of its upper triangle
// survive parsing. A repeated position replaces its previous value.
using Constraint_Matrix = std::vector<Sparse_Entry>;

// One column of P, reshaped into its square block. See the SDPA
// Schur equation S_ij = Tr((L_X^-1 F_i L_Y)^T (L_X^-1 F_j L_Y)).
inline Matrix
initialize_P_column(const Cholesky_Factor &X_cholesky,
                    const Constraint_Matrix &F, const Matrix &L_Y)
{
  const auto n = L_Y.Height();
  SDPB_ASSERT_EQUAL(L_Y.Width(), n);
  SDPB_ASSERT_EQUAL(X_cholesky.get_L().Height(), n);
  // Multiply on the right first. SparseSymm keeps the exponents of the
  // individual products until they have been summed. Converting F to
  // row-scaled residues first could discard a small entry multiplied
  // by a large row of L_Y.
  Matrix P(n, n);
  SparseSymm(F, L_Y, P);
  X_cholesky.lower_triangular_solve(P);
  return P;
}
}
