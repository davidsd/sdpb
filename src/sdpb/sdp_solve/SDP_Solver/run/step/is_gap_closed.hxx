#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Abstract_Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/Solver_Parameters.hxx"

namespace Sdpb
{
// At a point without residues the objectives differ by Tr(X Y).
// Compare that to the gap threshold in units of the current objectives.
// This predicts when to refine a point. It never accepts an answer.
template <class Solver, class Matrix_Type>
bool is_gap_closed(const Solver_Parameters &parameters, const Solver &solver,
                   const Matrix_Type &X, const Matrix_Type &Y)
{
  return frobenius_product_symmetric(X, Y)
         < parameters.duality_gap_threshold
             * Max(Abs(solver.primal_objective) + Abs(solver.dual_objective),
                   BigFloat(1));
}
}
