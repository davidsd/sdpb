#pragma once

#include "Solution.hxx"
#include "Solution_Data.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdp_solve/z_normalization.hxx"
#include "sdpb/sdpa_solve/sdpa_solve.hxx"

#include <El.hpp>

#include <memory>
#include <utility>
#include <vector>

namespace Sdpb
{
inline std::vector<El::BigFloat>
to_vector(const El::DistMatrix<El::BigFloat, El::STAR, El::STAR> &column)
{
  SDPB_ASSERT_EQUAL(column.Width(), 1);
  std::vector<El::BigFloat> result;
  result.reserve(column.Height());
  for(int64_t row = 0; row < column.Height(); ++row)
    result.push_back(column.LockedMatrix()(row, 0));
  return result;
}

inline El::Matrix<El::BigFloat>
to_column(const std::vector<El::BigFloat> &vector)
{
  El::Matrix<El::BigFloat> result(vector.size(), 1);
  for(size_t row = 0; row < vector.size(); ++row)
    result(row, 0) = vector[row];
  return result;
}

inline El::BigFloat primal_error(const SDP_Solver &solver)
{
  return solver.primal_error();
}
inline El::BigFloat primal_error(const Sdpa::SDP_Solver &solver)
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
make_solution(SDP_Solver &solver, const SDP &sdp,
              const std::shared_ptr<const Block_Layout<Block_Info>> &layout,
              const SDP_Solver_Terminate_Reason &terminate_reason)
{
  auto data = std::make_unique<Solution_Data>();
  data->layout = layout;
  data->x = std::move(solver.x.blocks);
  data->X = std::move(solver.X.blocks);
  data->Y = std::move(solver.Y.blocks);

  Solution result(std::move(data));
  set_summary(solver, terminate_reason, result);
  result.primal_error_matrix = solver.primal_error_P;
  result.primal_error_vector = solver.primal_error_p;
  // Each block has a copy of y
  result.y = to_vector(
    El::DistMatrix<El::BigFloat, El::STAR, El::STAR>(solver.y.blocks.at(0)));
  // sdp.normalization is read only on rank 0
  if(sdp.normalization.has_value())
    result.z = z_values(to_column(result.y), sdp.normalization.value());
  return result;
}

// The solver continues from this solution, as from a checkpoint. It has the
// solution's layout.
inline void set_start(SDP_Solver &solver, const Solution &start)
{
  solver.x.blocks = start.data().x;
  solver.X.blocks = start.data().X;
  solver.Y.blocks = start.data().Y;
  for(auto &block : solver.y.blocks)
    {
      SDPB_ASSERT(static_cast<size_t>(block.Height()) == start.y.size(),
                  "warm_start has N=", start.y.size(),
                  ", the SDP has N=", block.Height());
      for(int64_t row = 0; row < block.LocalHeight(); ++row)
        for(int64_t column = 0; column < block.LocalWidth(); ++column)
          block.SetLocal(row, column, start.y[block.GlobalRow(row)]);
    }
}

namespace Sdpa
{
inline void set_start(SDP_Solver &solver, const Solution &start)
{
  const size_t primal_dimension = solver.x.Height();
  // The caller could have changed x
  SDPB_ASSERT(start.x.size() == primal_dimension, "warm_start has ",
              start.x.size(), " variables x, the SDP has ", primal_dimension);
  for(size_t row = 0; row < primal_dimension; ++row)
    solver.x.SetLocal(row, 0, start.x[row]);
  solver.X.blocks = start.data().X;
  solver.Y.blocks = start.data().Y;
}

// Takes X and Y out of the solver, which can't be used after it
inline Solution
make_solution(SDP_Solver &solver, const SDP &,
              const std::shared_ptr<const Block_Layout<Block_Info>> &layout,
              const SDP_Solver_Terminate_Reason &terminate_reason)
{
  auto data = std::make_unique<Solution_Data>();
  data->layout = layout;
  data->X = std::move(solver.X.blocks);
  data->Y = std::move(solver.Y.blocks);

  Solution result(std::move(data));
  set_summary(solver, terminate_reason, result);
  result.x = to_vector(solver.x);
  return result;
}
}
}
