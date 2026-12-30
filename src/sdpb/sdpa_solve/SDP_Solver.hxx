#pragma once

#include "S_Method.hxx"
#include "SDP.hxx"
#include "SDP_Solver/Solver_State.hxx"
#include "sdpb/matrix/Q_Cholesky.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/step/Direction_Accuracy.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/SDP_Solver/Jumps.hxx"
#include "sdpb/sdp_solve/SDP_Solver/Residue_Errors.hxx"
#include "sdpb/sdp_solve/SDP_Solver_Terminate_Reason.hxx"

#include "sdpb/sdp_solve/Solver_Parameters.hxx"
#include "sdpb/sdpb_util/Higher_Precision_Needed.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <chrono>
#include <deque>
#include <filesystem>
#include <optional>

namespace Sdpb
{
namespace Sdpa
{
// SDPSolver contains the data structures needed during the running of
// the interior point algorithm.  Each structure is allocated when an
// SDPSolver is initialized, and reused in each iteration.
//
struct SDP_Solver
{
  // a Vector of length m
  // Duplicated among all blocks.
  Matrix x;

  // a Block_Diagonal_Matrix with block sizes given by
  // sdp.psdMatrixBlockDims()
  Block_Diagonal_Matrix X;

  // a Block_Diagonal_Matrix with the same structure as X
  Block_Diagonal_Matrix Y;

  /********************************************/
  // Solver status

  BigFloat primal_objective, // c . x
    dual_objective,          // Tr (F_0 Y)
    duality_gap;             // normalized difference of objectives

  // Discrepancy in the primal equality constraints, a
  // Block_Diagonal_Matrix with the same structure as X, called 'P' in
  // the manual:
  //
  //   PrimalResidues = \sum_i F_i x_i - F_0 - X
  //
  Block_Diagonal_Matrix primal_residues;

  // |P|
  BigFloat primal_error;

  // Discrepancy in the dual equality constraints, a Vector of length
  // P, called 'd' in the manual:
  //
  //   dualResidues = c - Tr(F_* Y)
  //
  Matrix dual_residues;
  BigFloat dual_error; // maxAbs(dualResidues)
  BigFloat R_error;    // maxAbs(R = mu * I - XY)

  // What the steps so far would have left of the errors if they had none of
  // their own, neither rounding nor those of a direction computed with fewer
  // bits: a step of length t leaves 1 - t. There are no vector equations on the
  // primal side, so the p error is zero.
  std::optional<Residue_Errors> expected_errors;
  // At the current point. None before the first step
  Jumps jumps;
  Direction_Accuracy direction_accuracy;
  // How many bits of the last search direction were right, see Direction_Error
  std::optional<double> direction_bits;
  // How many bits the traces lost to cancellation when S was formed last, the
  // largest number over all processes. The next step's traces get as many more
  int64_t bits_lost_in_traces = 0;

  // Iterations (steps) done by run()
  int64_t num_iterations = 0;
  // Steps that were computed again with full precision
  Repeated_Steps repeated_steps;
  // The last periodic checkpoint has the current point: no step came after it
  bool checkpoint_is_current = false;

  // start: as for Sdpb::SDP_Solver
  SDP_Solver(const Solver_Parameters &parameters, const Verbosity &verbosity,
             const bool &require_initial_checkpoint,
             const Block_Info &block_info,
             std::optional<Solver_State> start = std::nullopt);

  SDP_Solver_Terminate_Reason
  run(const Environment &env, const Solver_Parameters &parameters,
      const Verbosity &verbosity,
      const boost::property_tree::ptree &parameter_properties,
      const Block_Info &block_info, const SDP &sdp,
      const std::chrono::time_point<std::chrono::high_resolution_clock>
        &start_time,
      const std::filesystem::path &iterations_json_path, Timers &timers);

  // One step. The same factor of S serves the predictor and corrector.
  // step_as_feasible: choose the centering parameter as at a point that is
  // primal and dual feasible.
  // accuracy: of S and its factor, which serve only to find the direction. All
  // bits without it.
  // If the bits weren't enough, it returns what failed, and the iterate is
  // unchanged. step_with_enough_bits() calls it. Collective.
  [[nodiscard]] std::optional<Precision_Failure>
  step(const Environment &env, const Solver_Parameters &parameters,
       const Verbosity &verbosity, size_t total_psd_rows,
       bool step_as_feasible, const std::optional<Factor_Accuracy> &accuracy,
       const Block_Info &block_info, const SDP &sdp,
       const Block_Diagonal_Cholesky &X_cholesky,
       const Block_Diagonal_Cholesky &Y_cholesky, const S_Method &s_method,
       Q_Cholesky &S, BigFloat &mu, BigFloat &beta_corrector,
       BigFloat &primal_step_length, BigFloat &dual_step_length,
       bool &terminate_now, Timers &timers, BigFloat &S_cond_number,
       BigFloat &max_block_cond_number,
       std::string &max_block_cond_number_name);

  // Only files published by this rank in this solve may be retired.
  std::deque<std::filesystem::path> written_checkpoints;

  void
  save_checkpoint(const std::filesystem::path &checkpoint_directory,
                  const Block_Info &block_info, const Verbosity &verbosity,
                  const boost::property_tree::ptree &parameter_properties);
  bool
  load_checkpoint(const std::filesystem::path &checkpoint_directory,
                  const Block_Info &block_info, const Verbosity &verbosity,
                  const bool &require_initial_checkpoint);
};
}
}
