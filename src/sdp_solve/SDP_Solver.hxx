//=======================================================================
// Copyright 2014-2015 David Simmons-Duffin.
// Distributed under the MIT License.
// (See accompanying file LICENSE or copy at
//  http://opensource.org/licenses/MIT)
//=======================================================================

#pragma once

#include "Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "Block_Matrix/Flat_Matrix_Workspace.hxx"
#include "SDP.hxx"
#include "SDP_Solver_Terminate_Reason.hxx"

#include "Solver_Parameters.hxx"
#include "sdpb_util/Timers/Timers.hxx"
#include "SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context.hxx"

#include <filesystem>
#include <memory>

// Sub-grids for Q, see SDP_Solver/run/step/Q_Grids.hxx
class Q_Grids;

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
  // Duplicated among all blocks.
  // TODO replace with El::DistMatrix<El::BigFloat, El::STAR, El::STAR>
  Block_Vector y;

  // a Paired_Block_Diagonal_Matrix with the same structure as X
  Paired_Block_Diagonal_Matrix Y;

  /********************************************/
  // Solver status

  // NB: here, primalObjective and dualObjective refer to the current
  // values of the objective functions.  In the class SDP, they refer
  // to the vectors c and b.  Hopefully the name-clash won't cause
  // confusion.
  El::BigFloat primal_objective, // f + c . x
    dual_objective,              // f + b . y
    duality_gap;                 // normalized difference of objectives

  // Discrepancy in the primal equality constraints, a
  // Paired_Block_Diagonal_Matrix with the same structure as X, called 'P' in
  // the manual:
  //
  //   PrimalResidues = \sum_p A_p x_p - X
  //
  Paired_Block_Diagonal_Matrix primal_residues;

  // primal_error is max of both primal_residues and p=(b - B^T x)
  El::BigFloat primal_error_P, primal_error_p; // |P| and |p|
  El::BigFloat primal_error() const
  {
    return std::max(primal_error_P, primal_error_p);
  }

  // Discrepancy in the dual equality constraints, a Vector of length
  // P, called 'd' in the manual:
  //
  //   dualResidues = c - Tr(A_* Y) - B y
  //
  Block_Vector dual_residues;
  El::BigFloat dual_error; // maxAbs(dualResidues)
  El::BigFloat R_error;    // maxAbs(R = mu * I - XY)

  // Sizes of the terms in each residual, when using a precision-aware floor.
  El::BigFloat primal_scale_P, primal_scale_p, dual_scale;

  int64_t current_generation;
  boost::optional<int64_t> backup_generation;

  // Number of steps taken by the last run()
  int64_t num_steps = 0;

  // Set by load_checkpoint(): a text checkpoint without any X_matrix or
  // Y_matrix file was loaded, so X = Y = 0 (see sdpb --reconstructXYmu)
  bool loaded_without_XY = false;

  // sdp is read only by the two-set start scale when no checkpoint
  // is loaded (its b decides whether the scale applies).
  SDP_Solver(const Solver_Parameters &parameters, const Verbosity &verbosity,
             const bool &require_initial_checkpoint,
             const Block_Info &block_info, const El::Grid &grid,
             const size_t &dual_objective_b_height,
             const SDP *sdp = nullptr);

  SDP_Solver_Terminate_Reason
  run(const Environment &env, const Solver_Parameters &parameters,
      const Verbosity &verbosity,
      const boost::property_tree::ptree &parameter_properties,
      const Block_Info &block_info, const SDP &sdp, const El::Grid &grid,
      const std::chrono::time_point<std::chrono::high_resolution_clock>
        &start_time,
      const std::filesystem::path &iterations_json_path, Timers &timers,
      El::Matrix<int32_t> &block_timings_ms,
      // If not null, the BigInt syrk context (shared memory windows) is
      // created there on the first run and reused by later runs
      // (resident mode, sdpb --controlDir). It depends only on the block
      // structure.
      std::unique_ptr<BigInt_Shared_Memory_Syrk_Context>
        *persistent_syrk_context
      = nullptr);

  void step(
    const Environment &env, const Solver_Parameters &parameters,
    const Verbosity &verbosity, const std::size_t &total_psd_rows,
    const bool &is_primal_and_dual_feasible, const Block_Info &block_info,
    const SDP &sdp, const El::Grid &grid, const Q_Grids *q_grids,
    const Paired_Block_Diagonal_Matrix &X_cholesky,
    const Paired_Block_Diagonal_Matrix &Y_cholesky,
    const std::array<
      std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
      &A_X_inv,
    const std::array<
      std::vector<std::vector<std::vector<El::DistMatrix<El::BigFloat>>>>, 2>
      &A_Y,
    const Block_Vector &primal_residue_p,
    BigInt_Shared_Memory_Syrk_Context &bigint_syrk_context,
    Flat_Matrix_Workspace &workspace, El::BigFloat &mu,
    El::BigFloat &beta_corrector, El::BigFloat &primal_step_length,
    El::BigFloat &dual_step_length, bool &terminate_now, Timers &timers,
    El::Matrix<int32_t> &block_timings_ms, El::BigFloat &Q_cond_number,
    El::BigFloat &max_block_cond_number,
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

// On a cold start, multiply each local block of X by 2^e_b and
// of Y by 2^-e_b, e_b the start scale pmp2sdp's two-set encoding wrote to
// the SDP's control.json (given_initial_scale_log2()), when the objective
// b has a nonzero entry; a feasibility problem (b = 0) starts as given. With
// sdp null it is applied. Nothing happens if the SDP has no
// initial_scale_log2. Collective (all ranks).
void apply_encoding_start_scale(const Block_Info &block_info,
                                Paired_Block_Diagonal_Matrix &X,
                                Paired_Block_Diagonal_Matrix &Y,
                                const Verbosity &verbosity,
                                const SDP *sdp);
