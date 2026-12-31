#include "refine_point.hxx"
#include "iterative_refinement.hxx"
#include "compute_search_direction/compute_search_direction.hxx"
#include "../compute_residues_and_errors.hxx"
#include "../constraint_matrix_weighted_sum.hxx"
#include "../optimality.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>

namespace Sdpb
{
// The largest rounding error of a residue with so many terms, two units in the
// last place for each, relative to their magnitudes. It is not more than in
// feasibility_with_errors(). The scales differ, so a point can still fail
// there. Then the solve goes on.
BigFloat
max_relative_rounding_error(const size_t precision, const size_t num_terms)
{
  BigFloat error(num_terms);
  error.gmp_float >>= gmp::Precision() - 1;
  return Min(error / (1 - error), relative_rounding_error(precision));
}

BigFloat
max_excess_over_rounding_bounds(const Matrix &residue, const Matrix &bound,
                                const BigFloat &threshold)
{
  BigFloat result(0);
  for(int64_t row = 0; row < residue.Height(); ++row)
    {
      const auto error = Abs(residue.Get(row, 0));
      if(error >= threshold)
        result = Max(result, error - bound.Get(row, 0));
    }
  return result;
}

BigFloat max_excess_over_rounding_bounds(const Block_Vector &residues,
                                         const Block_Vector &rounding_bounds,
                                         const BigFloat &threshold)
{
  BigFloat result(0);
  for(size_t index = 0; index < residues.blocks.size(); ++index)
    result = Max(result, max_excess_over_rounding_bounds(
                           residues.blocks[index],
                           rounding_bounds.blocks.at(index), threshold));
  return mpi::AllReduce(result, mpi::MAX, mpi::COMM_WORLD);
}

namespace
{
// b - B^T x: each block is summed first, then the blocks, then b is added
size_t num_primal_terms(const Block_Info &block_info)
{
  const auto block_heights = block_info.schur_block_sizes();
  return *std::max_element(block_heights.begin(), block_heights.end())
         + block_heights.size() + 1;
}

// c - Tr(A Y) - B y
size_t num_dual_terms(const Block_Info &block_info, const int64_t N)
{
  size_t max_basis_height = 0;
  for(size_t block = 0; block < block_info.num_points.size(); ++block)
    for(const size_t parity : {0, 1})
      max_basis_height = std::max(
        max_basis_height, block_info.get_bilinear_bases_height(block, parity));
  return 2 * max_basis_height + N + 4;
}

// A residue is good enough if it is below the threshold or below its bound, see
// optimality.hxx
struct Residue_Limits
{
  BigFloat threshold;
  BigFloat relative_rounding_error;
};

// Refine the point until its residues are only rounding errors, or don't become
// smaller. Return false if they are still above the limits. The point has the
// smallest that were found.
//
// - compute_residues(point) and compute_scales(point) return a Block_Vector.
// - refine(point, residues) returns the refined point.
template <class Point, class Compute_Residues, class Compute_Scales,
          class Refine>
bool remove_residues(Point &point, const Residue_Limits &limits,
                     const Compute_Residues &compute_residues,
                     const Compute_Scales &compute_scales,
                     const Refine &refine)
{
  const auto compute_rounding_bounds = [&](const Point &p) {
    Block_Vector result = compute_scales(p);
    result *= limits.relative_rounding_error;
    return result;
  };
  Block_Vector bounds;
  const auto residues = refine_while_improving(
    point, compute_residues, refine, [&](const Block_Vector &r, bool refresh) {
      if(refresh)
        bounds = compute_rounding_bounds(point);
      return max_excess_over_rounding_bounds(r, bounds, 0);
    });
  return max_excess_over_rounding_bounds(
           residues, compute_rounding_bounds(point), limits.threshold)
         == BigFloat(0);
}

// b - B^T x, the same on all processes, as a Block_Vector with one block
Block_Vector compute_primal_residues(const Block_Info &block_info,
                                     const SDP &sdp, const Block_Vector &x)
{
  Block_Vector result;
  result.blocks.emplace_back();
  BigFloat primal_error;
  compute_primal_residues_and_error_p_b_Bx(
    block_info, sdp, x, result.blocks.front(), primal_error);
  AllReduce(result.blocks.front(), mpi::COMM_WORLD);
  return result;
}

// The scales of compute_primal_residues()
Block_Vector primal_scales(const SDP &sdp, const Block_Vector &x)
{
  Block_Vector result;
  result.blocks.push_back(primal_equation_scales(sdp, x));
  return result;
}
}

bool Point_Refinement::solve_primal_equations(Primal_Point &point) const
{
  Scoped_Timer timer(timers, "refinePrimalPoint");
  const Residue_Limits limits{
    parameters.primal_error_threshold,
    max_relative_rounding_error(parameters.precision,
                                num_primal_terms(block_info))};
  // Solve S ddx = B ddy, B^T ddx = residue
  const auto refine = [&](const Block_Vector &x,
                          const Block_Vector &residues) {
    Block_Vector ddx(block_info.schur_block_sizes(), block_info.block_indices);
    ddx.set_zero();
    // The right-hand side is the sum of ddy over all processes, and each of
    // them has the whole residue.
    Matrix ddy(residues.blocks.front());
    if(mpi::Rank() != 0)
      Zero(ddy);
    solve_schur_complement_equation(schur_complement_cholesky,
                                    schur_off_diagonal, Q, ddx, ddy);
    ddx += x;
    return ddx;
  };

  const bool is_solution = remove_residues(
    point.x, limits,
    [&](const Block_Vector &x) {
      return compute_primal_residues(block_info, sdp, x);
    },
    [&](const Block_Vector &x) { return primal_scales(sdp, x); }, refine);
  // X = sum_p A_p x[p], also if x needed no refinement: terms that cancel can
  // have left an error in X that the equations for x don't show.
  Paired_Block_Diagonal_Matrix zero(block_info.psd_matrix_block_sizes(),
                                    block_info.block_indices);
  zero.set_zero();
  compute_primal_residues_by_terms(block_info, sdp.bilinear_bases, point.x,
                                   zero, point.X);
  return is_solution;
}

bool Point_Refinement::solve_dual_equations(Dual_Point &new_point) const
{
  Scoped_Timer timer(timers, "refineDualPoint");
  const Residue_Limits limits{
    parameters.dual_error_threshold,
    max_relative_rounding_error(
      parameters.precision,
      num_dual_terms(block_info, sdp.dual_objective_b.Height()))};
  // Solve S ddx - B ddy = -residues, B^T ddx = 0.
  // The change of Y is the symmetric part of -X^{-1} (sum_p A_p ddx[p]) Y,
  // with X and Y of the current point, whose S is decomposed.
  const auto refine = [&](const Dual_Point &point,
                          const Block_Vector &residues) {
    Block_Vector ddx(residues);
    ddx *= BigFloat(-1);
    Matrix ddy(point.y.Height(), 1);
    Zero(ddy);
    solve_schur_complement_equation(schur_complement_cholesky,
                                    schur_off_diagonal, Q, ddx, ddy);
    const auto psd_sizes = block_info.psd_matrix_block_sizes();
    Paired_Block_Diagonal_Matrix ddX(psd_sizes, block_info.block_indices),
      minus_ddY(psd_sizes, block_info.block_indices);
    constraint_matrix_weighted_sum(block_info, sdp.bilinear_bases, ddx, ddX);
    multiply(ddX, solver.Y, minus_ddY);
    cholesky_solve(X_cholesky, minus_ddY);
    minus_ddY.symmetrize();
    Dual_Point result(point);
    result.y += ddy;
    result.Y -= minus_ddY;
    return result;
  };

  return remove_residues(
    new_point, limits,
    [&](const Dual_Point &p) {
      Block_Vector residues(block_info.schur_block_sizes(),
                            block_info.block_indices);
      compute_dual_residues_by_terms(block_info, sdp, p.y, p.Y, residues);
      return residues;
    },
    [&](const Dual_Point &p) {
      return dual_scales(block_info, sdp, p.y, p.Y);
    },
    refine);
}

bool Point_Refinement::refine_primal(
  Primal_Point &new_primal, const BigFloat &max_fraction_to_boundary) const
{
  auto refined = new_primal;
  if(!solve_primal_equations(refined)
     || !stays_inside(X_cholesky, solver.X, refined.X,
                      max_fraction_to_boundary))
    return false;
  new_primal = std::move(refined);
  return true;
}

bool Point_Refinement::refine_dual(
  Dual_Point &new_dual, const BigFloat &max_fraction_to_boundary) const
{
  auto refined = new_dual;
  if(!solve_dual_equations(refined)
     || !stays_inside(Y_cholesky, solver.Y, refined.Y,
                      max_fraction_to_boundary))
    return false;
  new_dual = std::move(refined);
  return true;
}
}
