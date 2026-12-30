#include "Approx_Objective.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/compute_objectives.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/compute_residues_and_errors.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/optimality.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <fstream>
#include <iomanip>

namespace Sdpb
{
namespace
{
// The first six fields of out.txt are shared with SDPB 3.1.
struct Saved_Optimum
{
  BigFloat primal, dual, primal_error, dual_error;
};

Saved_Optimum read_optimum(const std::filesystem::path &path)
{
  std::ifstream input(path);
  std::string name, reason;
  char equals, end;
  SDPB_ASSERT(input >> name >> equals >> std::quoted(reason) >> end
                && name == "terminateReason" && equals == '=' && end == ';'
                && reason == "found primal-dual optimal solution",
              "Expected a primal-dual optimum in ", path);
  const auto number = [&](const char *field) {
    BigFloat value;
    SDPB_ASSERT(input >> name >> equals >> value >> end && name == field
                  && equals == '=' && end == ';',
                "Cannot read ", field, " in ", path);
    return value;
  };
  const auto primal = number("primalObjective");
  const auto dual = number("dualObjective");
  number("dualityGap");
  return {primal, dual, number("primalError"), number("dualError")};
}

BigFloat absolute_product_sum(Matrix a, Matrix b)
{
  EntrywiseAbs(a);
  EntrywiseAbs(b);
  return Dotu(a, b);
}
}

void check_solution(const std::filesystem::path &path, const Block_Info &info,
                    const SDP &sdp, const Solver_State &state,
                    const bool linear_only, Timers &timers)
{
  const auto &x = state.x;
  const auto &y = state.y;
  BigFloat primal, dual, gap;
  compute_objectives(sdp, x, y, primal, dual, gap, timers);
  BigFloat sum(0);
  for(size_t i = 0; i < x.blocks.size(); ++i)
    sum += absolute_product_sum(sdp.primal_objective_c.blocks[i], x.blocks[i]);
  const auto primal_scale = Abs(sdp.objective_const) + mpi::AllReduce(sum);
  const auto dual_scale
    = Abs(sdp.objective_const) + absolute_product_sum(sdp.dual_objective_b, y);

  Matrix residue;
  BigFloat p, P, d, P_scale, d_scale;
  compute_primal_residues_and_error_p_b_Bx(info, sdp, x, residue, p);
  const Matrix scales = primal_equation_scales(sdp, x);
  const auto p_scale = MaxAbs(scales);
  if(!linear_only)
    {
      Paired_Block_Diagonal_Matrix matrix_residues(
        info.psd_matrix_block_sizes(), info.block_indices);
      Block_Vector dual_residues;
      compute_residues_and_errors_by_terms(info, sdp, x, state.X, y, state.Y,
                                           matrix_residues, P, dual_residues,
                                           d, timers);
      P_scale = max_primal_matrix_scale(info, sdp, x, state.X);
      d_scale = dual_scales(info, sdp, y, state.Y).max_abs();
    }

  rethrow_on_all_processes("Checking the saved optimum", [&] {
    if(mpi::Rank() != 0)
      return;
    const auto saved = read_optimum(path);
    const auto rounding = relative_rounding_error(gmp::Precision());
    // out.txt reports max(P,p), so each primal error has an upper bound.
    const auto check
      = [&](const char *name, const BigFloat &value, const BigFloat &reference,
            const BigFloat &scale, const BigFloat &excess) {
          const auto tolerance = rounding * scale;
          std::cerr << name << " = " << value << ", saved " << reference
                    << ", rounding allowance " << tolerance << '\n';
          SDPB_ASSERT(excess <= tolerance, name, " inconsistent with ", path,
                      " by ", excess, " (rounding allowance ", tolerance,
                      "). Check --sdp, --solutionDir and --precision.");
        };
    check("primalObjective", primal, saved.primal, primal_scale,
          Abs(primal - saved.primal));
    check("dualObjective", dual, saved.dual, dual_scale,
          Abs(dual - saved.dual));
    check("primalError (b - B^T x)", p, saved.primal_error, p_scale,
          p - saved.primal_error);
    if(!linear_only)
      {
        check("primalError (Ax - X)", P, saved.primal_error, P_scale,
              P - saved.primal_error);
        check("dualError", d, saved.dual_error, d_scale, d - saved.dual_error);
      }
  });
}
}
