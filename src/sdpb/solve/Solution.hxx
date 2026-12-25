#pragma once

#include "sdpb/sdp_solve/SDP_Solver_Terminate_Reason.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"

#include <El.hpp>

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace Sdpb
{
struct Solution_Data;

// What the results of Sdpb::solve() and Sdpa::solve() have in common, on every
// rank. The names are those of the SDPB manual, as in out.json.
struct Solution_Summary
{
  SDP_Solver_Terminate_Reason terminate_reason
    = SDP_Solver_Terminate_Reason::MaxIterationsExceeded;
  // The iterations (steps) of the run that gave this result
  int64_t num_iterations = 0;
  // With SIGTERM_Received, the objectives and errors are those before the last
  // step (zeros if there was no step)
  El::BigFloat primal_objective, dual_objective, duality_gap;
  El::BigFloat primal_error, dual_error;
};

// The result of solve(). Each rank has the scalars and y, and its own part of
// x, X and Y, which are named as in the files of --writeSolution.
//
// A Solution has MPI communicators: destroy it before the Environment, and
// several of them in the same order on all ranks. Its memory is not in the
// limits of Solver_Parameters (max_memory), which count only what the solver
// allocates.
class Solution : public Solution_Summary
{
public:
  // P-err and p-err in the solver's output: primal_error is the larger one
  El::BigFloat primal_error_matrix, primal_error_vector;
  // Of length N, on every rank
  std::vector<El::BigFloat> y;
  // Of length N+1, only on rank 0, if the SDP has a normalization n: the
  // numbers in z.txt, with n.z = 1. They have all the digits that this needs,
  // which can be more than El::BigFloat has.
  std::optional<std::vector<Boost_Float>> z;

  // The blocks of this rank, by their number in the SDP. local_block below is
  // an index in this vector. Ranks may share a block: then each block below is
  // distributed over these ranks, and copying it to another distribution (e.g.
  // El::DistMatrix<El::BigFloat, El::STAR, El::STAR>) is collective over them.
  [[nodiscard]] const std::vector<size_t> &block_indices() const;
  // A column
  [[nodiscard]] const El::DistMatrix<El::BigFloat> &
  x(size_t local_block) const;
  // Symmetric, parity = 0 or 1. Empty for parity 1 if the block has only one
  // sample point.
  [[nodiscard]] const El::DistMatrix<El::BigFloat> &
  X(size_t local_block, size_t parity) const;
  [[nodiscard]] const El::DistMatrix<El::BigFloat> &
  Y(size_t local_block, size_t parity) const;

  // For solve()
  explicit Solution(std::unique_ptr<const Solution_Data> data);
  [[nodiscard]] const Solution_Data &data() const;

  Solution(Solution &&other) noexcept;
  Solution &operator=(Solution &&other) noexcept;
  Solution(const Solution &) = delete;
  Solution &operator=(const Solution &) = delete;
  ~Solution();

private:
  std::unique_ptr<const Solution_Data> _data;
};

namespace Sdpa
{
struct Solution_Data;

// The result of Sdpa::solve(). As Sdpb::Solution, with the parts that an SDPA
// problem has: minimize c.x, X = sum_i F_i x_i - F_0 >= 0.
class Solution : public Solution_Summary
{
public:
  // On every rank
  std::vector<El::BigFloat> x;

  [[nodiscard]] const std::vector<size_t> &block_indices() const;
  // Symmetric
  [[nodiscard]] const El::DistMatrix<El::BigFloat> &
  X(size_t local_block) const;
  [[nodiscard]] const El::DistMatrix<El::BigFloat> &
  Y(size_t local_block) const;

  // For solve()
  explicit Solution(std::unique_ptr<const Solution_Data> data);
  [[nodiscard]] const Solution_Data &data() const;

  Solution(Solution &&other) noexcept;
  Solution &operator=(Solution &&other) noexcept;
  Solution(const Solution &) = delete;
  Solution &operator=(const Solution &) = delete;
  ~Solution();

private:
  std::unique_ptr<const Solution_Data> _data;
};
}
}
