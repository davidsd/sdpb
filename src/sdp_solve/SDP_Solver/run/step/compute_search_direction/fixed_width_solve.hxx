#pragma once

// The search direction's block solves on
// the fixed-width floats of sdpb_util/fixed_width. In sdpb, used up to 960
// bits (Solver_Parameters::apply_behaviour).
//
// out = sign * Symmetrize(X^{-1} (A B - C)) for every block, with
// Symmetrize(M) = (M + M^T) / 2 and X^{-1} = L^{-T} L^{-1} (L = Cholesky of X):
//   Z  = Symmetrize(X^{-1} (PrimalResidues Y - R))     (sign +1)
//   dY = -Symmetrize(X^{-1} (dX Y - R))                (sign -1)
// El's path: Gemm, subtract, two Trsm, symmetrize (scale, transpose, add).
// Here, per block on its grid: L, B (= Y; cached while they don't change,
// hash-checked), A and C gathered; the columns of W = A B - C (each entry one
// exact accumulation, rounded once) and of X^{-1} W (two triangular solves)
// split over the grid's ranks and all-gathered; each rank writes its local
// entries of out. out must already have the blocks' shapes and distribution.

#include "sdpb_util/Timers/Timers.hxx"

#include <El.hpp>

#include <vector>

namespace Fixed_Width_Solve
{
  void x_inv_ab_minus_c(
    const std::vector<El::DistMatrix<El::BigFloat>> &L_X,
    const std::vector<El::DistMatrix<El::BigFloat>> &A,
    const std::vector<El::DistMatrix<El::BigFloat>> &B,
    const std::vector<El::DistMatrix<El::BigFloat>> &C, int sign, int limbs,
    std::vector<El::DistMatrix<El::BigFloat>> &out, Timers *timers);
}
