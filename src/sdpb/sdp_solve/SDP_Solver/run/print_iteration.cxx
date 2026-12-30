#include "print_iteration.hxx"
#include "sdpb/sdp_solve/SDP_Solver.hxx"
#include "sdpb/sdpb_util/ostream/set_stream_precision.hxx"

#include <chrono>
#include <fstream>
#include <iostream>
#include <iomanip>

namespace Sdpb
{
void print_num_repeated_steps(const Repeated_Steps &steps,
                              const Verbosity &verbosity)
{
  if(!steps.total || verbosity < Verbosity::regular || mpi::Rank() != 0)
    return;
  Output("Steps computed again with full precision: ", steps.total);
  if(steps.below_minimum)
    Output("Repeated steps still below ",
           Direction_Accuracy::min_direction_bits,
           " right bits: ", steps.below_minimum,
           ". Increase --precision to improve the search direction.");
}

void print_iteration(
  const std::filesystem::path &iterations_json_path, const int &iteration,
  const BigFloat &mu, const BigFloat &primal_step_length,
  const BigFloat &dual_step_length, const BigFloat &beta_corrector,
  const Iteration_Values &values,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &solver_start_time,
  const std::chrono::time_point<std::chrono::high_resolution_clock>
    &iteration_start_time,
  const BigFloat &Q_cond_number, const BigFloat &max_block_cond_number,
  const std::string &max_block_cond_number_name, const Verbosity &verbosity)
{
  if(mpi::Rank() != 0)
    return;

  const double iteration_time_seconds
    = std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::high_resolution_clock::now() - iteration_start_time)
        .count()
      / 1000.0;
  const double runtime_seconds
    = std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::high_resolution_clock::now() - solver_start_time)
        .count()
      / 1000.0;

  // Print to stdout
  if(verbosity >= Verbosity::regular)
    {
      std::cout << std::left << std::setw(4) << iteration << "  "

                << std::right << std::setw(8)
                << static_cast<size_t>(runtime_seconds) << " "

                << std::left << std::setw(8) << std::setprecision(2)
                << std::showpoint << static_cast<double>(mu) << " "

                << std::showpos << std::setw(11) << std::setprecision(3)
                << static_cast<double>(values.primal_objective) << " "

                << std::setw(11) << std::setprecision(3)
                << static_cast<double>(values.dual_objective) << " "

                << std::noshowpos << std::setw(10) << std::setprecision(3)
                << static_cast<double>(values.duality_gap) << " "

                << std::showpos << std::setw(11) << std::setprecision(3)
                << static_cast<double>(values.primal_error_P) << " ";
      if(values.primal_error_p)
        std::cout << std::setw(11)
                  << static_cast<double>(*values.primal_error_p) << " ";
      std::cout << std::setw(11) << std::setprecision(3)
                << static_cast<double>(values.dual_error) << " "

                << std::noshowpos << std::setw(8) << std::setprecision(3)
                << static_cast<double>(primal_step_length) << " "

                << std::setw(8) << std::setprecision(3)
                << static_cast<double>(dual_step_length) << " "

                << std::setw(4) << std::setprecision(3)
                << static_cast<double>(beta_corrector) << "\n"

                << std::flush;
    }

  // Add iteration to out/iterations.json
  // TODO: always or only for verbosity >= regular?
  // Seems that we can write it always, if it isn't too slow.
  std::ofstream os_json(iterations_json_path, std::ios::app);
  if(os_json.good())
    {
      if(iteration != 1)
        os_json << ",";

      os_json << "\n{ \"iteration\":" << iteration;
      os_json << std::setprecision(3) << std::fixed;
      os_json << ", \"total_time\": " << runtime_seconds
              << ", \"iter_time\": " << iteration_time_seconds;
      os_json << std::defaultfloat;
      set_stream_precision(os_json);
      os_json << ", \"mu\": \"" << mu << "\""
              << ", \"P-obj\": \"" << values.primal_objective << "\""
              << ", \"D-obj\": \"" << values.dual_objective << "\""
              << ", \"gap\": \"" << values.duality_gap << "\""
              << ", \"P-err\": \"" << values.primal_error_P << "\"";
      if(values.primal_error_p)
        os_json << ", \"p-err\": \"" << *values.primal_error_p << "\"";
      os_json << ", \"D-err\": \"" << values.dual_error << "\""
              << ", \"R-err\": \"" << values.R_error << "\""
              << ", \"P-step\": \"" << primal_step_length << "\""
              << ", \"D-step\": \"" << dual_step_length << "\""
              << ", \"beta\": \"" << beta_corrector << "\""
              << ", \"direction_bits\": \"" << values.direction_bits << "\""
              << ", \"Q_cond_number\": \"" << Q_cond_number << "\""
              << ", \"max_block_cond_number\": \"" << max_block_cond_number
              << "\""
              << ", \"block_name\": \"" << max_block_cond_number_name << "\""
              << " }";
      SDPB_ASSERT(Q_cond_number >= 1, SDPB_DEBUG_STRING(Q_cond_number));
      SDPB_ASSERT(max_block_cond_number >= 1,
                  SDPB_DEBUG_STRING(max_block_cond_number));
      SDPB_ASSERT(!max_block_cond_number_name.empty());
    }
  if(verbosity >= Verbosity::trace)
    {
      Output("Cholesky condition number of Q: ", Q_cond_number);
      Output("Max Cholesky condition number among blocks: ",
             max_block_cond_number, ", ", max_block_cond_number_name);
    }
}
}
