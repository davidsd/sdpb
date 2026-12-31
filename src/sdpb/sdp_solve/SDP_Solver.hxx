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
#include "SDP_Solver_Terminate_Reason.hxx"

#include "Solver_Parameters.hxx"
#include "sdpb/matrix/Q_Cholesky.hxx"
#include "sdpb/sdpb_util/Higher_Precision_Needed.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <chrono>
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
struct SDP_Solver : Solver_State
{
  using Block_Info_Type = Block_Info;
  using SDP_Type = SDP;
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

  std::vector<std::optional<int>> schur_inverse_words;
  // What the steps so far would have left of primal_error_P, primal_error_p and
  // dual_error in exact arithmetic. A step of length t leaves 1 - t. A
  // prediction, to tell if the point counts as feasible.
  std::optional<Residue_Errors> expected_errors;
  // At the current point. None before the first step
  Jumps jumps;

  // One-based within this run, including a failed iteration.
  size_t current_iteration = 0;
  // Iterations (steps) done by run()
  int64_t num_iterations = 0;
  // The last periodic checkpoint has the current point: no step came after it
  bool checkpoint_is_current = false;
  bool cold_start = false;

  // Set when run() returns HigherPrecisionNeeded
  std::optional<Precision_Failure> precision_failure;

  int64_t current_generation;
  boost::optional<int64_t> backup_generation;

  SDP_Solver(const Solver_Parameters &parameters, const Verbosity &verbosity,
             const bool &require_initial_checkpoint,
             const Block_Info &block_info,
             const size_t &dual_objective_b_height);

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
  // If the bits weren't enough, it returns what failed, and the iterate is
  // unchanged. Collective.
  [[nodiscard]] std::optional<Precision_Failure>
  step(const Environment &env, const Solver_Parameters &parameters,
       const Verbosity &verbosity, const std::size_t &total_psd_rows,
       const bool &step_as_feasible,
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

  void
  save_checkpoint(const std::filesystem::path &checkpoint_directory,
                  const Verbosity &verbosity,
                  const boost::property_tree::ptree &parameter_properties);
  bool
  load_checkpoint(const std::filesystem::path &checkpoint_directory,
                  const Block_Info &block_info, const Verbosity &verbosity,
                  const bool &require_initial_checkpoint);
};
}
