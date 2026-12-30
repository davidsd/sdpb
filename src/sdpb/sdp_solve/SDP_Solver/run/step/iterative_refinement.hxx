#pragma once

#include "step_length.hxx"

namespace Sdpb
{
// Upper limit on relative rounding errors in a sum of num_terms.
BigFloat max_relative_rounding_error(size_t precision, size_t num_terms);

// Local. A residue below the threshold counts as zero.
BigFloat
max_excess_over_rounding_bounds(const Matrix &residue, const Matrix &bound,
                                const BigFloat &threshold);

// Solve for the remaining residue until a correction no longer helps.
// measure(residues, refresh) can reuse its rounding bounds until a point
// appears to satisfy them. Then check again with that point's own bounds.
template <class Point, class Compute_Residues, class Refine, class Measure>
auto refine_while_improving(Point &point,
                            const Compute_Residues &compute_residues,
                            const Refine &refine, const Measure &measure)
{
  // Each refinement removes nearly all of the error, so a few are enough. The
  // loop below usually ends because another one doesn't help any more.
  constexpr int max_refinements = 64;

  auto residues = compute_residues(point);
  BigFloat excess = measure(residues, true);
  for(int i = 0; i < max_refinements && excess > BigFloat(0); ++i)
    {
      Point new_point = refine(point, residues);
      auto new_residues = compute_residues(new_point);
      const BigFloat new_excess = measure(new_residues, false);
      if(!(new_excess < excess))
        break;
      point = std::move(new_point);
      residues = std::move(new_residues);
      excess = new_excess;
      if(excess == BigFloat(0))
        excess = measure(residues, true);
    }
  return residues;
}

// For a point after a step that isn't full. Below the threshold, a change can
// still be larger than an eigenvalue of X or Y. It may take half of the way to
// the boundary that is left.
inline BigFloat
max_fraction_after_partial_step(const Solver_Parameters &parameters)
{
  return (1 + parameters.step_length_reduction) / 2;
}

// Is the way from M to new_M at most this fraction of the way to the boundary
// of the positive matrices, in the same direction? Collective
template <class Matrix_Type>
bool stays_inside(const Block_Diagonal_Cholesky &M_cholesky,
                  const Matrix_Type &M, const Matrix_Type &new_M,
                  const BigFloat &max_fraction_to_boundary)
{
  auto dM = new_M;
  dM -= M;
  return !step_limiting_eigenvalue(M_cholesky, M, dM,
                                   max_fraction_to_boundary);
}
}
