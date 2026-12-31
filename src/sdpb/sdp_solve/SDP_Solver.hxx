//=======================================================================
// Copyright 2014-2015 David Simmons-Duffin.
// Distributed under the MIT License.
// (See accompanying file LICENSE or copy at
//  http://opensource.org/licenses/MIT)
//=======================================================================

#pragma once

#include "Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "SDP.hxx"
#include "SDP_Solver/Jumps.hxx"
#include "SDP_Solver/Solver_State.hxx"
#include "SDP_Solver/Residue_Errors.hxx"
#include "SDP_Solver/run/step/Direction_Accuracy.hxx"
#include "SDP_Solver_Terminate_Reason.hxx"

#include "Solver_Parameters.hxx"
#include "sdpb/matrix/Q_Cholesky.hxx"
#include "sdpb/sdpb_util/Higher_Precision_Needed.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <chrono>
#include <deque>
#include <filesystem>
#include <optional>
#include <vector>

namespace Sdpb
{
// The largest scale of a kind of residues. Computing it costs a pass over all
// blocks, so it is kept for several iterations.
struct Rounding_Scale
{
  // Empty until it is needed for the first time
  std::optional<BigFloat> value;
  int num_reuses = 0;
};
// For the errors primal_error_P, primal_error_p and dual_error
struct Rounding_Scales
{
  Rounding_Scale P, p, dual;
};

// SDPSolver contains the data structures needed during the running of
// the interior point algorithm.  Each structure is allocated when an
// SDPSolver is initialized, and reused in each iteration.
//
struct SDP_Solver
{
  // a Vector of length P = sdp.primalObjective.size()
  Block_Vector x;

  // a Paired_Block_Diagonal_Matrix with block sizes given by
  // sdp.psdMatrixBlockDims()
  Paired_Block_Diagonal_Matrix X;

  // a Vector of length N = sdp.dualObjective.size()
  // The same on every process.
  Matrix y;

  // a Paired_Block_Diagonal_Matrix with the same structure as X
  Paired_Block_Diagonal_Matrix Y;

  // What x, X, y and Y refer to: the record of the SDP. It is saved with them
  std::optional<Problem_Record> problem;

  /********************************************/
  // Solver status

  // NB: here, primalObjective and dualObjective refer to the current
  // values of the objective functions.  In the class SDP, they refer
  // to the vectors c and b.  Hopefully the name-clash won't cause
  // confusion.
  BigFloat primal_objective, // f + c . x
    dual_objective,          // f + b . y
    duality_gap;             // normalized difference of objectives

  // Discrepancy in the primal equality constraints, a
  // Paired_Block_Diagonal_Matrix with the same structure as X, called 'P' in
  // the manual:
  //
  //   PrimalResidues = \sum_p A_p x_p - X
  //
  Paired_Block_Diagonal_Matrix primal_residues;

  // primal_error is max of both primal_residues and p=(b - B^T x)
  BigFloat primal_error_P, primal_error_p; // |P| and |p|
  BigFloat primal_error() const
  {
    return std::max(primal_error_P, primal_error_p);
  }

  // Discrepancy in the dual equality constraints, a Vector of length
  // P, called 'd' in the manual:
  //
  //   dualResidues = c - Tr(A_* Y) - B y
  //
  Block_Vector dual_residues;
  BigFloat dual_error; // maxAbs(dualResidues)
  BigFloat R_error;    // maxAbs(R = mu * I - XY)

  // Feasibility checks can reuse these scales without changing the point.
  // Only the serial part of the solver updates them. Reset on each run.
  mutable Rounding_Scales rounding_scales;

  // For each block of the Schur complement, the precision that the
  // inverse of its Cholesky factor needed in the last iteration. The next
  // iteration tries it first if the accuracy mode is unchanged. So the
  // last digits can depend on it too, not only the speed. It isn't in a
  // checkpoint.
  std::vector<std::optional<Inverse_Precision>> inverse_precision;
  // It isn't in a checkpoint either.
  Direction_Accuracy direction_accuracy;
  // How many bits of the last search direction were right, see Direction_Error
  std::optional<double> direction_bits;
  // What the steps so far would have left of primal_error_P, primal_error_p and
  // dual_error if they had no errors of their own, neither rounding nor those
  // of a direction computed with fewer bits: a step of length t leaves 1 - t. A
  // prediction, to tell if the point counts as feasible.
  std::optional<Residue_Errors> expected_errors;
  // At the current point. None before the first step
  Jumps jumps;

  // One-based within this run, including a failed iteration.
  size_t current_iteration = 0;
  // Iterations (steps) done by run()
  int64_t num_iterations = 0;
  // Steps that were computed again with full precision
  Repeated_Steps repeated_steps;
  // The last periodic checkpoint has the current point: no step came after it
  bool checkpoint_is_current = false;
  bool cold_start = false;
  // Only set after reading a complete text state, never for a binary start.
  std::filesystem::path loaded_text_state;
  // A generation identifies a binary state within checkpoint_in.
  std::optional<int64_t> loaded_binary_generation;
  // Rank zero retires the consumed retry after the first complete successor.
  bool retry_pending_retirement = false;
  void retire_retry(const std::filesystem::path &checkpoint_directory,
                    const Block_Info &block_info);

  // Set when run() returns HigherPrecisionNeeded
  std::optional<Precision_Failure> precision_failure;

  // start: the state of another solve, with blocks of the same sizes, to go on
  // from instead of a checkpoint or parameters.initial_matrix_scale_*.
  // Collective.
  SDP_Solver(const Solver_Parameters &parameters, const Verbosity &verbosity,
             const bool &require_initial_checkpoint,
             const Block_Info &block_info, const SDP &sdp,
             std::optional<Solver_State> start = std::nullopt);

  SDP_Solver_Terminate_Reason
  run(const Environment &env, const Solver_Parameters &parameters,
      const Verbosity &verbosity,
      const boost::property_tree::ptree &parameter_properties,
      const Block_Info &block_info, const SDP &sdp,
      const std::chrono::time_point<std::chrono::high_resolution_clock>
        &start_time,
      const std::filesystem::path &iterations_json_path, Timers &timers);

  // One step. step_as_feasible: choose the centering parameter and the step
  // lengths as at a point that is primal and dual feasible.
  // accuracy: of the factors that serve only to find the direction. All bits
  // without it.
  // If the bits weren't enough, it returns what failed, and the iterate is
  // unchanged. step_with_enough_bits() calls it. Collective.
  [[nodiscard]] std::optional<Precision_Failure>
  step(const Environment &env, const Solver_Parameters &parameters,
       const Verbosity &verbosity, const std::size_t &total_psd_rows,
       const bool &step_as_feasible,
       const std::optional<Factor_Accuracy> &accuracy,
       const Block_Info &block_info, const SDP &sdp,
       const Block_Diagonal_Cholesky &X_cholesky,
       const Block_Diagonal_Cholesky &Y_cholesky,
       const Paired_Block_Diagonal_Matrix &A_X_inv,
       const Paired_Block_Diagonal_Matrix &A_Y, const Matrix &primal_residue_p,
       Q_Cholesky &Q, BigFloat &mu, BigFloat &beta_corrector,
       BigFloat &primal_step_length, BigFloat &dual_step_length,
       bool &terminate_now, Timers &timers, BigFloat &Q_cond_number,
       BigFloat &max_block_cond_number,
       std::string &max_block_cond_number_name);

  // Only files published by this rank for this destination may be retired.
  std::deque<std::filesystem::path> written_checkpoints;

  void
  save_checkpoint(const std::filesystem::path &checkpoint_directory,
                  const Block_Info &block_info, const Verbosity &verbosity,
                  const boost::property_tree::ptree &parameter_properties);
  bool
  load_checkpoint(const std::filesystem::path &checkpoint_directory,
                  const Block_Info &block_info, const Verbosity &verbosity,
                  const bool &require_initial_checkpoint, const SDP &sdp);
  // For a solver that has x, X, y and Y of another solve, of a problem with
  // this record: throws if they don't fit the SDP, and changes them to its
  // scale. Collective.
  void
  check_and_rescale_start(const std::optional<Problem_Record> &start_problem,
                          const Block_Info &block_info,
                          const Verbosity &verbosity, const SDP &sdp);
};
}
