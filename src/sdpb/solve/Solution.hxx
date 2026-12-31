#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/sdp_solve/SDP_Solver_Terminate_Reason.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace Sdpb
{
struct Solution_Data;

// What the results of Sdpb::solve() and Sdpa::solve() have in common, on every
// process. The names are those of the SDPB manual, as in out.json.
struct Solution_Summary
{
  // HigherPrecisionNeeded: the solver could not do its next step with this
  // precision. The Solution has what it reached.
  // InitialPointOffScale: the first step was almost zero, see
  // Solver_Parameters::initial_matrix_scale_primal and _dual.
  SDP_Solver_Terminate_Reason terminate_reason
    = SDP_Solver_Terminate_Reason::MaxIterationsExceeded;
  // The iterations (steps) of the run that gave this result
  int64_t num_iterations = 0;
  // With SIGTERM_Received and InitialPointOffScale, the objectives and errors
  // are those before the last step (zeros if there was no step)
  BigFloat primal_objective, dual_objective, duality_gap;
  BigFloat primal_error, dual_error;
};

// The result of solve(). Each process has the scalars and y, and its own
// blocks of x, X and Y, which are named as in the files of --writeSolution.
//
// Its memory is not in the limits of Solver_Parameters (max_memory), which
// count only what the solver allocates. What it frees stays with the process,
// for the matrices of the next solve.
class Solution : public Solution_Summary
{
public:
  // P-err and p-err in the solver's output: primal_error is the larger one
  BigFloat primal_error_matrix, primal_error_vector;
  // Of length N, on every process
  std::vector<BigFloat> y;
  // Of length N+1, only on rank 0, if the SDP has a normalization n: the
  // numbers in z.txt, with n.z = 1. They have all the digits that this needs,
  // which can be more than BigFloat has.
  std::optional<std::vector<Boost_Float>> z;

  // The blocks of this process, by their number in the SDP. Each block belongs
  // to one process, which has all of it. local_block below is an index in this
  // vector.
  //
  // y and z above are in the original basis, that of pmp2sdp's input. x, X and
  // Y refer to the SDP as it was written: pmp2sdp can use another basis, the
  // working basis, and other weights of the sample points.
  [[nodiscard]] const std::vector<size_t> &block_indices() const;
  // A column
  [[nodiscard]] const Matrix &x(size_t local_block) const;
  // Symmetric, parity = 0 or 1. Empty for parity 1 if the block has only one
  // sample point.
  [[nodiscard]] const Matrix &X(size_t local_block, size_t parity) const;
  [[nodiscard]] const Matrix &Y(size_t local_block, size_t parity) const;

  // For solve()
  explicit Solution(std::unique_ptr<Solution_Data> data);
  [[nodiscard]] const Solution_Data &data() const;
  [[nodiscard]] std::unique_ptr<Solution_Data> take_data() &&;

  // For a solution that starts several solves, since solve() takes its
  // warm_start over. X and Y are then in memory twice. Not collective.
  [[nodiscard]] Solution copy() const;

  // Only for the next request on the same loaded SDP. Other warm starts
  // may change the working basis or unrelated blocks of B.
  void prepare_for_next_ope_request();

  Solution(Solution &&other) noexcept;
  Solution &operator=(Solution &&other) noexcept;
  Solution(const Solution &) = delete;
  Solution &operator=(const Solution &) = delete;
  ~Solution();

private:
  std::unique_ptr<Solution_Data> _data;
};

namespace Sdpa
{
struct Solution_Data;

// The result of Sdpa::solve(). As Sdpb::Solution, with the parts that an SDPA
// problem has: minimize c.x, X = sum_i F_i x_i - F_0 >= 0.
class Solution : public Solution_Summary
{
public:
  // On every process
  std::vector<BigFloat> x;

  [[nodiscard]] const std::vector<size_t> &block_indices() const;
  // Symmetric
  [[nodiscard]] const Matrix &X(size_t local_block) const;
  [[nodiscard]] const Matrix &Y(size_t local_block) const;

  // For solve()
  explicit Solution(std::unique_ptr<Solution_Data> data);
  [[nodiscard]] const Solution_Data &data() const;
  [[nodiscard]] std::unique_ptr<Solution_Data> take_data() &&;

  // For a solution that starts several solves, since solve() takes its
  // warm_start over. X and Y are then in memory twice. Not collective.
  [[nodiscard]] Solution copy() const;

  Solution(Solution &&other) noexcept;
  Solution &operator=(Solution &&other) noexcept;
  Solution(const Solution &) = delete;
  Solution &operator=(const Solution &) = delete;
  ~Solution();

private:
  std::unique_ptr<Solution_Data> _data;
};
}
}
