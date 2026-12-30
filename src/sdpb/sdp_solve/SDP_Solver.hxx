//=======================================================================
// Copyright 2014-2015 David Simmons-Duffin.
// Distributed under the MIT License.
// (See accompanying file LICENSE or copy at
//  http://opensource.org/licenses/MIT)
//=======================================================================

#pragma once

#include "Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "SDP.hxx"
#include "SDP_Solver_Terminate_Reason.hxx"

#include "Solver_Parameters.hxx"
#include "sdpb/matrix/Q_Cholesky.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>
#include <optional>
#include <vector>

namespace Sdpb
{
// SDPSolver contains the data structures needed during the running of
// the interior point algorithm.  Each structure is allocated when an
// SDPSolver is initialized, and reused in each iteration.
//
struct SDP_Solver
{
  using Block_Info_Type = Block_Info;
  using SDP_Type = SDP;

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

  // For each block of the Schur complement, the number of words with which the
  // last iteration inverted its Cholesky factor. The next iteration starts
  // from it. Only the speed depends on it.
  std::vector<std::optional<int>> schur_inverse_words;

  // Iterations (steps) done by run()
  int64_t num_iterations = 0;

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

  void
  step(const Environment &env, const Solver_Parameters &parameters,
       const Verbosity &verbosity, const std::size_t &total_psd_rows,
       const bool &is_primal_and_dual_feasible, const Block_Info &block_info,
       const SDP &sdp, const Block_Diagonal_Cholesky &X_cholesky,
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
