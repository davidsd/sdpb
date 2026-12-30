#pragma once

#include "Direction_Accuracy.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/compute_feasible_and_termination.hxx"

namespace Sdpb
{
// x and X, or y and Y, after a step
struct Primal_Point
{
  Block_Vector x;
  Paired_Block_Diagonal_Matrix X;
};
struct Dual_Point
{
  Matrix y;
  Paired_Block_Diagonal_Matrix Y;
};

// A step leaves errors of its own in the equations. The functions below remove
// them where the solve can end, using the Cholesky decompositions of the current
// step. This is iterative refinement: solve the same equations again for the
// residue that is left. (The corrector is something else, the second solve for
// the search direction.)
//
// new_primal and new_dual are the points after the step. They change so that
// they solve the primal or the dual equations as well as possible: each residue
// has to be below its threshold, or below the rounding errors of its own terms.
// The solver has to go on with these points: another way to add up the same step
// can round differently.
//
// A refined point counts only if its X or Y stays well inside the positive
// matrices. Otherwise the point stays as it was.
struct Point_Refinement
{
  const Solver_Parameters &parameters;
  const Block_Info &block_info;
  const SDP &sdp;
  // The point before the step, and its decompositions
  const SDP_Solver &solver;
  const Block_Diagonal_Cholesky &X_cholesky;
  const Block_Diagonal_Cholesky &Y_cholesky;
  const Schur_Complement_Cholesky &schur_complement_cholesky;
  const Block_Matrix &schur_off_diagonal;
  const Q_Cholesky &Q;
  Timers &timers;

  // False if the errors can't be removed. The new X or Y goes at most this
  // fraction of the way to the boundary of the positive matrices. Collective.
  bool refine_primal(Primal_Point &new_primal,
                     const BigFloat &max_fraction_to_boundary) const;
  bool refine_dual(Dual_Point &new_dual,
                   const BigFloat &max_fraction_to_boundary) const;

private:
  // Refine the point so that it solves the primal equations, with X computed
  // from x, or the dual ones. If it can't, the result is false, and the point
  // has the smallest errors that were found. Collective.
  bool solve_primal_equations(Primal_Point &point) const;
  bool solve_dual_equations(Dual_Point &point) const;
};

// The largest amount by which a residue exceeds its own rounding bound.
// Residues below the threshold count as zero. Collective.
BigFloat max_excess_over_rounding_bounds(const Block_Vector &residues,
                                         const Block_Vector &rounding_bounds,
                                         const BigFloat &threshold);
}
