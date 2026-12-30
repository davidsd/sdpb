#pragma once

#include "Solution.hxx"
#include "Solution_Data.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdp_solve/z_normalization.hxx"

#include "sdpb/sdpa_solve/sdpa_solve.hxx"

#include <memory>
#include <utility>
#include <vector>

namespace Sdpb
{
inline std::vector<BigFloat> to_vector(const Matrix &column)
{
  SDPB_ASSERT_EQUAL(column.Width(), 1);
  std::vector<BigFloat> result;
  result.reserve(column.Height());
  for(int64_t row = 0; row < column.Height(); ++row)
    result.push_back(column.Get(row, 0));
  return result;
}

inline Matrix to_column(const std::vector<BigFloat> &vector)
{
  Matrix result(vector.size(), 1);
  for(size_t row = 0; row < vector.size(); ++row)
    result.Set(row, 0, vector[row]);
  return result;
}

inline BigFloat primal_error(const SDP_Solver &solver)
{
  return solver.primal_error();
}

inline BigFloat primal_error(const Sdpa::SDP_Solver &solver)
{
  return solver.primal_error;
}

template <class TSolver>
void set_summary(const TSolver &solver,
                 const SDP_Solver_Terminate_Reason &terminate_reason,
                 Solution_Summary &solution)
{
  solution.terminate_reason = terminate_reason;
  solution.num_iterations = solver.num_iterations;
  solution.primal_objective = solver.primal_objective;
  solution.dual_objective = solver.dual_objective;
  solution.duality_gap = solver.duality_gap;
  solution.primal_error = primal_error(solver);
  solution.dual_error = solver.dual_error;
}

// Takes x, X and Y out of the solver: after it, the solver has only y and the
// numbers
inline Solution
make_solution(SDP_Solver &solver, const SDP &sdp, const Block_Info &block_info,
              const SDP_Solver_Terminate_Reason &terminate_reason)
{
  Solution result(std::make_unique<Solution_Data>(
    Solution_Data{gmp::Precision(), static_cast<size_t>(solver.y.Height()),
                  block_info, std::move(solver.x.blocks),
                  std::move(solver.X.blocks), std::move(solver.Y.blocks)}));
  set_summary(solver, terminate_reason, result);
  result.primal_error_matrix = solver.primal_error_P;
  result.primal_error_vector = solver.primal_error_p;
  result.y = to_vector(solver.y);
  // sdp.normalization is read only on rank 0
  if(sdp.normalization.has_value())
    result.z = z_values(z_normalization::printed_entries(to_column(result.y)),
                        sdp.normalization.value(), gmp::Precision());
  return result;
}

// The solver continues from this solution, as from a checkpoint
inline void set_start(SDP_Solver &solver, const Solution &start)
{
  solver.x.blocks = start.data().x;
  solver.X.blocks = start.data().X;
  solver.Y.blocks = start.data().Y;
  solver.y = to_column(start.y);
}

namespace Sdpa
{
// Takes x, X and Y out of the solver, which can't be used after it
inline Solution
make_solution(SDP_Solver &solver, const SDP &, const Block_Info &block_info,
              const SDP_Solver_Terminate_Reason &terminate_reason)
{
  auto x = to_vector(solver.x);
  Solution result(std::make_unique<Solution_Data>(Solution_Data{
    gmp::Precision(),
    block_info,
    {std::move(solver.x), std::move(solver.X), std::move(solver.Y)}}));
  set_summary(solver, terminate_reason, result);
  result.x = std::move(x);
  return result;
}
}
}
