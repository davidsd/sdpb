#pragma once

#include "Solution.hxx"
#include "Solution_Data.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdp_solve/to_original_basis.hxx"
#include "sdpb/sdp_solve/z_normalization.hxx"
#include "sdpb/sdpa_solve/sdpa_solve.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <memory>
#include <optional>
#include <string>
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

inline bool have_same_sizes(const Block_Info &a, const Block_Info &b)
{
  return a.dimensions == b.dimensions && a.num_points == b.num_points;
}
inline bool
have_same_sizes(const Sdpa::Block_Info &a, const Sdpa::Block_Info &b)
{
  return a.primal_dimension == b.primal_dimension
         && a.block_dimensions == b.block_dimensions;
}

// Throws if a solve can't start from the solution of another one.
template <class TSolution, class TBlock_Info>
void check_warm_start(const TSolution &warm_start,
                      const TBlock_Info &block_info)
{
  const auto &data = warm_start.data();
  SDPB_ASSERT(have_same_sizes(data.block_info, block_info),
              "warm_start is the solution of an SDP with other block sizes or "
              "another number of variables");
  SDPB_ASSERT(data.block_info.block_indices == block_info.block_indices,
              "warm_start has different block ownership");
  SDPB_ASSERT(data.precision == gmp::Precision(),
              "warm_start is from a solve with precision ", data.precision,
              ", not ", gmp::Precision(),
              ". To go on with another precision, start from a checkpoint: "
              "solver.checkpoint_in.");
}

// Decimals as a column, rounded to the solver's numbers
inline Matrix to_matrix(const std::vector<std::string> &decimals)
{
  Matrix result(decimals.size(), 1);
  for(int64_t row = 0; row < result.Height(); ++row)
    result.Set(row, 0, BigFloat(decimals[row]));
  return result;
}

// y (in SDPA mode x) is a public member of warm_start, so the caller could
// have changed it. Returns the changed one, or nothing. unchanged: what
// make_solution() gave, needed only on rank 0. Throws if the length is wrong,
// or if the processes have different numbers. Collective.
inline std::optional<Matrix>
changed_vector(const std::string &name, const std::vector<BigFloat> &values,
               const Matrix &unchanged)
{
  const int64_t num_rows = unchanged.Height();
  const std::string action_name = "Checking warm_start." + name;
  rethrow_on_all_processes(action_name, [&] {
    SDPB_ASSERT(values.size() == size_t(num_rows), "warm_start.", name,
                " has length ", values.size(), ", not ", num_rows);
  });
  Matrix result(num_rows, 1);
  for(int64_t row = 0; row < num_rows; ++row)
    result.Set(row, 0, values[row]);
  Matrix on_rank_0(result);
  Broadcast(on_rank_0, 0, mpi::COMM_WORLD);
  bool is_changed = false;
  rethrow_on_all_processes(action_name, [&] {
    for(int64_t row = 0; row < num_rows; ++row)
      {
        SDPB_ASSERT(result.Get(row, 0) == on_rank_0.Get(row, 0), "warm_start.",
                    name, " must be the same on all processes: row=", row);
        if(mpi::Rank() == 0 && result.Get(row, 0) != unchanged.Get(row, 0))
          is_changed = true;
      }
  });
  mpi::Broadcast(is_changed, 0);
  if(!is_changed)
    return std::nullopt;
  return result;
}

// The state from which a solve starts. An unchanged y stays as the solver had
// it, which can be more accurate than BigFloat. Collective.
inline std::optional<Solver_State>
take_state(std::optional<Solution> warm_start)
{
  if(!warm_start.has_value())
    return std::nullopt;
  const auto &data = warm_start->data();
  const auto &original = data.original_functional;
  auto y = changed_vector("y", warm_start->y,
                          original.has_value() ? to_matrix(original->y)
                                               : data.state.y);
  rethrow_on_all_processes("Checking warm_start.y", [&] {
    SDPB_ASSERT(!y.has_value() || !original.has_value(),
                "warm_start.y was changed. That isn't possible for an SDP in "
                "a working basis: the solver has y in that basis, and "
                "warm_start.y is in the original one.");
  });
  auto state = std::move(std::move(*warm_start).take_data()->state);
  if(y.has_value())
    state.y = std::move(y.value());
  return state;
}

// Takes x, X, y and Y out of the solver, which can't be used after it.
// Collective.
inline Solution
make_solution(SDP_Solver &solver, const SDP &sdp, const Block_Info &block_info,
              const SDP_Solver_Terminate_Reason &terminate_reason,
              Timers &timers)
{
  // As in Solution_Data
  std::optional<Original_Functional> original_functional;
  if(sdp.working_basis.has_value())
    rethrow_on_all_processes("Changing y to the original basis", [&] {
      Scoped_Timer timer(timers, "to_original_basis");
      if(mpi::Rank() == 0)
        original_functional = to_original_basis(
          sdp.working_basis.value(), solver.y, sdp.normalization.value());
    });

  std::vector<BigFloat> y;
  std::optional<std::vector<Boost_Float>> z;
  if(sdp.working_basis.has_value())
    {
      Matrix original_y(solver.y.Height(), 1);
      if(mpi::Rank() == 0)
        {
          const auto &original = original_functional.value();
          original_y = to_matrix(original.y);
          z = z_values(original.y, original.normalization, original.precision);
        }
      Broadcast(original_y, 0, mpi::COMM_WORLD);
      y = to_vector(original_y);
    }
  else
    {
      y = to_vector(solver.y);
      // sdp.normalization is read only on rank 0
      if(sdp.normalization.has_value())
        z = z_values(z_normalization::printed_entries(solver.y),
                     sdp.normalization.value(), gmp::Precision());
    }

  Solution result(std::make_unique<Solution_Data>(Solution_Data{
    gmp::Precision(),
    block_info,
    {std::move(solver.x), std::move(solver.X), std::move(solver.y),
     std::move(solver.Y), std::move(solver.problem)},
    std::move(original_functional),
    solver.cold_start,
    solver.direction_accuracy}));
  set_summary(solver, terminate_reason, result);
  result.primal_error_matrix = solver.primal_error_P;
  result.primal_error_vector = solver.primal_error_p;
  result.y = std::move(y);
  result.z = std::move(z);
  return result;
}

namespace Sdpa
{
// The state from which a solve starts, see above. Collective.
inline std::optional<Solver_State>
take_state(std::optional<Solution> warm_start)
{
  if(!warm_start.has_value())
    return std::nullopt;
  const auto &data = warm_start->data();
  auto x = changed_vector("x", warm_start->x, data.state.x);
  auto state = std::move(std::move(*warm_start).take_data()->state);
  if(x.has_value())
    state.x = std::move(x.value());
  return state;
}

// Takes x, X and Y out of the solver, which can't be used after it
inline Solution
make_solution(SDP_Solver &solver, const SDP &, const Block_Info &block_info,
              const SDP_Solver_Terminate_Reason &terminate_reason, Timers &)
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
