#include "compute_bilinear_pairings/compute_bilinear_pairings.hxx"
#include "compute_feasible_and_termination.hxx"
#include "compute_objectives.hxx"
#include "optimality.hxx"
#include "../initial_point.hxx"
#include "compute_residues_and_errors.hxx"
#include "constraint_matrix_weighted_sum.hxx"
#include "iterations_json.hxx"
#include "print_iteration.hxx"
#include "save_c_minus_By.hxx"
#include "step/step_with_enough_bits.hxx"
#include "sdpb/sdp_solve/memory_estimates.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <boost/date_time/posix_time/posix_time.hpp>

#include <numeric>

namespace Sdpb
{
// The main solver loop

namespace fs = std::filesystem;

namespace
{
// Is the next step chosen as at a point that is primal and dual feasible?
// feasible: the current point, with all its errors.
//
// With Search_Direction_Precision::reduced, each step leaves errors far above
// the thresholds. They become smaller with the steps, and are removed at the
// end. So the solver goes on as at a feasible point if these errors are all
// that is left. Collective.
bool can_step_as_feasible(const Feasibility &feasible,
                          const Solver_Parameters &parameters,
                          const Block_Info &block_info, const SDP &sdp,
                          const SDP_Solver &solver,
                          const Paired_Block_Diagonal_Matrix &A_Y)
{
  if(feasible.primal && feasible.dual)
    return true;
  if(parameters.search_direction_precision == Search_Direction_Precision::full)
    return false;
  const auto without_errors = feasibility_with_errors(
    solver.expected_errors.value(), parameters, block_info, sdp, solver, A_Y);
  return (feasible.primal || without_errors.primal)
         && (feasible.dual || without_errors.dual);
}
}

SDP_Solver_Terminate_Reason SDP_Solver::run(
  const Environment &env, const Solver_Parameters &parameters,
  const Verbosity &verbosity,
  const boost::property_tree::ptree &parameter_properties,
  const Block_Info &block_info, const SDP &sdp,
  const std::chrono::time_point<std::chrono::high_resolution_clock> &start_time,
  const fs::path &iterations_json_path, Timers &timers)
{
  Solver_Runtime runtime(start_time);
  SDP_Solver_Terminate_Reason terminate_reason(
    SDP_Solver_Terminate_Reason::MaxIterationsExceeded);
  Scoped_Timer solver_timer(timers, "run");
  Scoped_Timer initialize_timer(timers, "initialize");
  if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
    {
      Output(boost::posix_time::second_clock::local_time(),
             " Start solver iterations");
    }
  if(verbosity >= Verbosity::regular)
    print_memory_estimate(env, parameters,
                          estimate_needed_bytes(env, block_info, sdp, *this));

  BigFloat primal_step_length(0), dual_step_length(0);

  Block_Diagonal_Cholesky X_cholesky, Y_cholesky;

  // Bilinear pairings needed for computing the Schur complement
  // matrix.  For example,
  //
  //   BilinearPairingsXInv.blocks[b].elt(
  //     (d_j+1) s + k1,
  //     (d_j+1) r + k2
  //   ) = v_{b,k1}^T (X.blocks[b]^{-1})^{(s,r)} v_{b,k2}
  //
  //     0 <= k1,k2 < block_info.num_points[j] = d_j + 1
  //     0 <= s,r < block_info.dimensions[j] = m_j
  //
  // where j corresponds to b and M^{(s,r)} denotes the (s,r)-th
  // (d_j+1)x(d_j+1) block of M.
  //
  // BilinearPairingsXInv has one block for each block of X.  The
  // dimension of BilinearPairingsXInv.block[b] is (d_j+1)*m_j.  See
  // SDP.h for more information on d_j and m_j.

  Paired_Block_Diagonal_Matrix A_X_inv(
    block_info.bilinear_pairing_block_sizes(), block_info.block_indices);

  // BilinearPairingsY is analogous to BilinearPairingsXInv, with
  // X^{-1} -> Y.

  Paired_Block_Diagonal_Matrix A_Y(block_info.bilinear_pairing_block_sizes(),
                                   block_info.block_indices);

  // Q = B^T L'^{-T} L'^{-1} B, where B = FreeVarMatrix and L' is the Cholesky
  // decomposition of the Schur complement matrix. Q is needed in the
  // factorization of the Schur complement equation. Q has dimension NxN,
  // where N is the dimension of the dual objective function.
  Q_Cholesky Q(sdp.dual_objective_b.Height(), mpi::COMM_WORLD);

  auto psd_sizes(block_info.psd_matrix_block_sizes());
  const size_t total_psd_rows
    = std::accumulate(psd_sizes.begin(), psd_sizes.end(), size_t(0));

  initialize_timer.stop();
  auto last_checkpoint_time(std::chrono::high_resolution_clock::now());

  const bool write_iterations_json_and_c_minus_By
    = !iterations_json_path.empty();
  const auto c_minus_By_dir_path
    = write_iterations_json_and_c_minus_By
        ? iterations_json_path.parent_path() / "c_minus_By"
        : fs::path();
  open_iterations_json(iterations_json_path, verbosity);

  // The iterate is unchanged when an iteration needs more precision.
  const auto record_precision_failure = [&](const Higher_Precision_Needed &e) {
    precision_failure = e.failure;
    terminate_reason = SDP_Solver_Terminate_Reason::HigherPrecisionNeeded;
  };

  rounding_scales = {};
  print_header(verbosity, Primal_Errors::matrix_and_vector);
  num_iterations = 0;
  repeated_steps = {};
  checkpoint_is_current = false;
  for(size_t iteration = 1;; ++iteration)
    {
      current_iteration = iteration;
      Scoped_Timer iteration_timer(timers,
                                   "iter_" + std::to_string(iteration));
      if(verbosity >= Verbosity::trace && mpi::Rank() == 0)
        {
          Output("Start iteration ", iteration, " at ",
                 boost::posix_time::second_clock::local_time());
        }

      // Prepare graceful exit if any process has received SIGTERM
      {
        const bool sigterm = mpi::AllReduce(env.sigterm_received(),
                                            mpi::LOGICAL_OR, mpi::COMM_WORLD);
        if(sigterm)
          {
            terminate_reason = SDP_Solver_Terminate_Reason::SIGTERM_Received;
            break;
          }
      }

      bool checkpoint_now(
        std::chrono::duration_cast<std::chrono::seconds>(
          std::chrono::high_resolution_clock::now() - last_checkpoint_time)
          .count()
        >= parameters.checkpoint_interval);
      // Time varies between cores, so follow the decision of the root.
      mpi::Broadcast(checkpoint_now, 0, mpi::COMM_WORLD);
      if(checkpoint_now)
        {
          Scoped_Timer save_timer(timers, "save_checkpoint");
          const auto write_start = Solver_Runtime::Clock::now();
          save_checkpoint(parameters.checkpoint_out, block_info, verbosity,
                          parameter_properties);
          last_checkpoint_time = std::chrono::high_resolution_clock::now();

          if(write_iterations_json_and_c_minus_By)
            {
              auto c_minus_By_path
                = c_minus_By_dir_path
                  / ("c_minus_By." + std::to_string(iteration) + ".json");
              save_c_minus_By(c_minus_By_path, block_info, sdp, y, verbosity,
                              timers);
            }
          runtime.checkpoint_written(write_start);
          checkpoint_is_current = true;
        }
      const auto iteration_start = Solver_Runtime::Clock::now();
      compute_objectives(sdp, x, y, primal_objective, dual_objective,
                         duality_gap, timers);

      try
        {
          Scoped_Timer cholesky_decomposition_timer(timers,
                                                    "choleskyDecomposition");
          rethrow_on_all_processes("Cholesky decomposition of X and Y", [&] {
            cholesky_decomposition(
              X, Cholesky_Factor::Prepare::solves_and_step_length, X_cholesky,
              block_info.block_indices, "X",
              Precision_Failure_Reason::cholesky_X);
            cholesky_decomposition(Y, Cholesky_Factor::Prepare::step_length,
                                   Y_cholesky, block_info.block_indices, "Y",
                                   Precision_Failure_Reason::cholesky_Y);
          });
        }
      catch(const Higher_Precision_Needed &e)
        {
          record_precision_failure(e);
          // The errors of this iterate, for the result. Computed by terms,
          // since the pairings below need the decomposition.
          compute_residues_and_errors_by_terms(
            block_info, sdp, x, X, y, Y, primal_residues, primal_error_P,
            dual_residues, dual_error, timers);
          Matrix primal_residue_p;
          compute_primal_residues_and_error_p_b_Bx(
            block_info, sdp, x, primal_residue_p, primal_error_p);
          break;
        }

      compute_bilinear_pairings(X_cholesky, Y, sdp.bases_blocks, A_X_inv, A_Y,
                                timers);
      if(verbosity >= Verbosity::trace)
        {
          print_allocation_message_per_node(env, "X_cholesky",
                                            get_allocated_bytes(X_cholesky));
          print_allocation_message_per_node(env, "Y_cholesky",
                                            get_allocated_bytes(Y_cholesky));
          print_allocation_message_per_node(env, "A_X_inv",
                                            get_allocated_bytes(A_X_inv));
          print_allocation_message_per_node(env, "A_Y",
                                            get_allocated_bytes(A_Y));
        }

      compute_dual_residues_and_error(block_info, sdp, y, A_Y, dual_residues,
                                      dual_error, timers);
      compute_primal_residues_and_error_P_Ax_X(
        block_info, sdp, x, X, primal_residues, primal_error_P, timers);

      Matrix primal_residue_p;
      compute_primal_residues_and_error_p_b_Bx(
        block_info, sdp, x, primal_residue_p, primal_error_p);
      if(verbosity >= Verbosity::trace)
        {
          print_allocation_message_per_node(
            env, "primal_residue_p", get_allocated_bytes(primal_residue_p));
        }

      const Termination termination = check_termination(
        parameters, block_info, sdp, *this, primal_residue_p, A_Y,
        primal_step_length, dual_step_length, iteration, runtime, timers);
      if(termination.reason)
        {
          terminate_reason = *termination.reason;
          break;
        }

      if(!expected_errors)
        expected_errors = {primal_error_P, primal_error_p, dual_error};

      BigFloat mu, beta_corrector;
      BigFloat Q_cond_number;
      BigFloat max_block_cond_number;
      std::string max_block_cond_number_name;
      bool terminate_now = false;
      checkpoint_is_current = false;
      try
        {
          const bool step_as_feasible = can_step_as_feasible(
            termination.feasible, parameters, block_info, sdp, *this, A_Y);
          step_with_enough_bits(
            parameters, verbosity, step_as_feasible, *this,
            [&](const std::optional<Factor_Accuracy> &accuracy) {
              return step(env, parameters, verbosity, total_psd_rows,
                          step_as_feasible, accuracy, block_info, sdp,
                          X_cholesky, Y_cholesky, A_X_inv, A_Y,
                          primal_residue_p, Q, mu, beta_corrector,
                          primal_step_length, dual_step_length, terminate_now,
                          timers, Q_cond_number, max_block_cond_number,
                          max_block_cond_number_name);
            });
        }
      catch(const Higher_Precision_Needed &e)
        {
          record_precision_failure(e);
          break;
        }

      if(terminate_now)
        {
          terminate_reason
            = SDP_Solver_Terminate_Reason::MaxComplementarityExceeded;
          break;
        }
      num_iterations = iteration;
      Scoped_Timer print_iteration_timer(timers, "print_iteration");
      print_iteration(
        iterations_json_path, iteration, mu, primal_step_length,
        dual_step_length, beta_corrector,
        {primal_objective, dual_objective, duality_gap, primal_error_P,
         primal_error_p, dual_error, R_error, direction_bits.value()},
        solver_timer.start_time(), iteration_timer.start_time(), Q_cond_number,
        max_block_cond_number, max_block_cond_number_name, verbosity);
      if(is_initial_point_off_scale(cold_start, iteration, primal_step_length,
                                    dual_step_length))
        {
          terminate_reason = SDP_Solver_Terminate_Reason::InitialPointOffScale;
          warn_about_initial_scale();
          break;
        }
      runtime.iteration_finished(iteration_start);
    }

  if(write_iterations_json_and_c_minus_By)
    close_iterations_json(iterations_json_path);
  print_num_repeated_steps(repeated_steps, verbosity);
  return terminate_reason;
}
}
