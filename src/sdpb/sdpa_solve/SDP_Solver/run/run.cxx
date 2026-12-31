#include "compute_residues_and_objectives.hxx"
#include "step/compute_S.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/compute_feasible_and_termination.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/iterations_json.hxx"
#include "sdpb/sdp_solve/SDP_Solver/run/print_iteration.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"
#include "sdpb/sdpa_solve/memory_estimates.hxx"

#include <boost/date_time/posix_time/posix_time.hpp>

#include <numeric>

namespace Sdpb::Sdpa
{
namespace fs = std::filesystem;

SDP_Solver_Terminate_Reason SDP_Solver::run(
  const Environment &env, const Solver_Parameters &parameters,
  const Verbosity &verbosity,
  const boost::property_tree::ptree &parameter_properties,
  const Block_Info &block_info, const SDP &sdp,
  const std::chrono::time_point<std::chrono::high_resolution_clock> &start_time,
  const fs::path &iterations_json_path, Timers &timers)
{
  SDP_Solver_Terminate_Reason terminate_reason(
    SDP_Solver_Terminate_Reason::MaxIterationsExceeded);
  Scoped_Timer solver_timer(timers, "run");
  Scoped_Timer initialize_timer(timers, "initialize");
  if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
    {
      Output(boost::posix_time::second_clock::local_time(),
             " Start solver iterations");
    }

  BigFloat primal_step_length(0), dual_step_length(0);

  const bool has_primal_objective
    = MaxAbs(sdp.primal_objective_c) != BigFloat(0);
  const bool has_dual_objective = sdp.sdp_block_F_0.max_abs() != BigFloat(0);
  Block_Diagonal_Cholesky X_cholesky, Y_cholesky;

  const size_t total_psd_rows
    = std::accumulate(block_info.block_dimensions.begin(),
                      block_info.block_dimensions.end(), size_t(0));

  // The Schur complement
  Q_Cholesky S(x.Height(), mpi::COMM_WORLD);
  S_Method s_method
    = From_Nonzeros_Of_F{trace_columns_per_range(env, parameters, x)};
  if(!prefer_nonzeros_of_F(sdp.sdp_blocks_F, Y))
    s_method = choose_P_memory_limits(env, parameters, sdp, *this);
  else if(verbosity >= Verbosity::regular)
    print_memory_estimate(
      env, parameters,
      estimate_trace_bytes(
        env, block_info, sdp, *this,
        std::get<From_Nonzeros_Of_F>(s_method).columns_per_range));
  if(verbosity >= Verbosity::debug && mpi::Rank() == 0)
    {
      if(const auto *limits
         = std::get_if<Q_Cholesky::P_Memory_Limits>(&s_method))
        Output(
          "S from P. Columns per range: ", limits->columns_per_range,
          ", memory to keep further blocks (GB): ", limits->kept_bytes / 1e9);
      else
        Output("S from the nonzeros of F. Local target columns per range: ",
               std::get<From_Nonzeros_Of_F>(s_method).columns_per_range);
    }

  initialize_timer.stop();
  auto last_checkpoint_time(std::chrono::high_resolution_clock::now());

  open_iterations_json(iterations_json_path, verbosity);

  print_header(verbosity, Primal_Errors::matrix);
  num_iterations = 0;
  for(int iteration = 1;; ++iteration)
    {
      Scoped_Timer iteration_timer(timers,
                                   "iter_" + std::to_string(iteration));
      if(verbosity >= Verbosity::trace && mpi::Rank() == 0)
        {
          Output("Start iteration ", iteration, " at ",
                 boost::posix_time::second_clock::local_time());
        }

      // Prepare graceful exit if any process has received SIGTERM
      if(mpi::AllReduce(env.sigterm_received(), mpi::LOGICAL_OR,
                        mpi::COMM_WORLD))
        {
          terminate_reason = SDP_Solver_Terminate_Reason::SIGTERM_Received;
          break;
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
          save_checkpoint(parameters.checkpoint_out, block_info, verbosity,
                          parameter_properties);
          last_checkpoint_time = std::chrono::high_resolution_clock::now();
        }
      compute_objectives(sdp, x, Y, primal_objective, dual_objective,
                         duality_gap, timers);
      // Before the decomposition, so that the errors reported are those of
      // this point if it fails.
      compute_dual_residues_and_error(sdp, Y, dual_residues, dual_error,
                                      timers);
      compute_primal_residues_and_error(sdp, x, X, primal_residues,
                                        primal_error, timers);
      {
        Scoped_Timer cholesky_decomposition_timer(timers,
                                                  "choleskyDecomposition");
        rethrow_on_all_processes("Cholesky decomposition of X and Y", [&] {
          cholesky_decomposition(
            X, Cholesky_Factor::Prepare::solves_and_step_length, X_cholesky,
            block_info.block_indices, "X");
          cholesky_decomposition(Y, Cholesky_Factor::Prepare::step_length,
                                 Y_cholesky, block_info.block_indices, "Y");
        });
      }

      if(verbosity >= Verbosity::trace)
        {
          print_allocation_message_per_node(env, "X_cholesky",
                                            get_allocated_bytes(X_cholesky));
          print_allocation_message_per_node(env, "Y_cholesky",
                                            get_allocated_bytes(Y_cholesky));
        }

      bool terminate_now, is_primal_and_dual_feasible;
      compute_feasible_and_termination(
        parameters, primal_error, dual_error, primal_objective, dual_objective,
        duality_gap, has_primal_objective, has_dual_objective,
        primal_step_length, dual_step_length, iteration, start_time,
        is_primal_and_dual_feasible, terminate_reason, terminate_now);
      if(terminate_now)
        {
          break;
        }

      BigFloat mu, beta_corrector;
      BigFloat Q_cond_number;
      BigFloat max_block_cond_number;
      std::string max_block_cond_number_name;
      step(env, parameters, verbosity, total_psd_rows,
           is_primal_and_dual_feasible, block_info, sdp, X_cholesky,
           Y_cholesky, s_method, S, mu, beta_corrector, primal_step_length,
           dual_step_length, terminate_now, timers, Q_cond_number,
           max_block_cond_number, max_block_cond_number_name);

      if(terminate_now)
        {
          terminate_reason
            = SDP_Solver_Terminate_Reason::MaxComplementarityExceeded;
          break;
        }
      num_iterations = iteration;
      Scoped_Timer print_iteration_timer(timers, "print_iteration");
      print_iteration(iterations_json_path, iteration, mu, primal_step_length,
                      dual_step_length, beta_corrector,
                      {primal_objective, dual_objective, duality_gap,
                       primal_error, std::nullopt, dual_error, R_error},
                      solver_timer.start_time(), iteration_timer.start_time(),
                      Q_cond_number, max_block_cond_number,
                      max_block_cond_number_name, verbosity);
    }

  close_iterations_json(iterations_json_path);
  return terminate_reason;
}
}
