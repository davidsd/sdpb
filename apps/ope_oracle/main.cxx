// Tests sets of OPE coefficients, one after another, with one SDP in memory.
// See docs/Usage.md

#include "Ellipsoid.hxx"
#include "replies.hxx"
#include "sdpb/solve/Loaded_SDP.hxx"
#include "sdpb/sdpb_util/Line_Input.hxx"
#include "sdpb/sdpb_util/power_of_2.hxx"
#include "sdpb/sdpb_util/reserve_standard_output.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"
#include "sdpb/solve/Solution_Data.hxx"
#include "sdpb/solve/run_program.hxx"
#include "sdpb/solve/solve.hxx"

#include <cerrno>
#include <chrono>
#include <iostream>

using namespace Sdpb;

namespace
{
// sdpb's exit code after SIGTERM
int sigterm_exit_code()
{
  return solve_status(SDP_Solver_Terminate_Reason::SIGTERM_Received).exit_code;
}

// Process zero writes. If the reader has gone, that isn't an error here:
// Line_Input ends the program as after SIGTERM. Collective.
void write_line(std::ostream &replies, const std::string &line)
{
  rethrow_on_all_processes("Writing a reply", [&] {
    if(mpi::Rank() != 0)
      return;
    replies.clear();
    errno = 0;
    replies << line << std::endl;
    SDPB_ASSERT(replies.good() || errno == EPIPE,
                "Cannot write to standard output");
  });
}

std::string name_of_start(const Solution &solution,
                          const std::filesystem::path &checkpoint)
{
  if(solution.data().cold_start)
    return "cold";
  return checkpoint.empty() ? "warm_start" : checkpoint.string();
}

int answer_requests(const Environment &env,
                    const std::filesystem::path &sdp_path,
                    const std::string &matrix_label,
                    SDPB_Parameters parameters, Reply_Stream &replies)
{
  // --maxRuntime is for the whole run, also for the time without a request
  const auto start_time = std::chrono::steady_clock::now();
  const auto max_runtime = parameters.solver.max_runtime;

  Line_Input requests(env, STDIN_FILENO, replies->handle());
  Loaded_SDP sdp(env, sdp_path, parameters);
  const auto block = sdp.constant_block(matrix_label);
  const int64_t n = block.dim;
  write_line(replies, header(matrix_label, n));

  std::optional<Solution> solution;
  for(size_t number = 1; const auto request = requests.next(); ++number)
    {
      Ellipsoid ellipsoid;
      try
        {
          ellipsoid = read_ellipsoid(*request, n);
        }
      catch(const Request_Error &e)
        {
          write_line(replies, error_reply(number, e.what()));
          continue;
        }

      const auto scale
        = sdp.combine_rows(block, region_coefficients(ellipsoid));
      parameters.solver.max_runtime
        = max_runtime
          - std::chrono::duration_cast<std::chrono::seconds>(
              std::chrono::steady_clock::now() - start_time)
              .count();
      mpi::Broadcast(parameters.solver.max_runtime, 0);
      solution = solve(env, sdp, parameters, std::move(solution));

      auto [M, X] = sdp.values(block, *solution);
      M *= BigFloat(1) / block.sample_weight;
      auto P = dual_matrix(ellipsoid, X);
      P *= power_of_2(scale.exponent) * block.sample_weight;
      write_line(
        replies,
        reply({number, *request,
               name_of_start(*solution, parameters.solver.checkpoint_in),
               *solution, std::move(M), std::move(P)}));
      if(const auto status = solve_status(solution->terminate_reason);
         !status.answered)
        return status.exit_code;
      // The next solve starts from this solution, in the same working basis.
      solution->prepare_for_next_ope_request();
      parameters.solver.checkpoint_in.clear();
      parameters.require_initial_checkpoint = false;
    }
  return requests.stopped_by_sigterm() ? sigterm_exit_code() : 0;
}
}

int main(int argc, char **argv)
{
  auto replies = reserve_standard_output();
  std::string matrix_label;
  SDP_Program program{
    "ope_oracle",
    boost::program_options::options_description("Options for ope_oracle"),
    replies};
  program.options.add_options()(
    "opeMatrix",
    boost::program_options::value<std::string>(&matrix_label)->required(),
    "The matrix M of constants to which the external operators contribute "
    "with lambda^T M lambda, by its \"label\" in the input of pmp2sdp. "
    "Requests are read from standard input, one JSON object per line: "
    "{\"center\": [\"1\", \"3/7\"], \"axes\": [[\"1/100\", \"0\"]]} for the "
    "vectors lambda = center + sum_k u_k axis_k with sum_k u_k^2 <= 1. "
    "Replies are written to standard output, the log to standard error.");
  program.accepts_sdpa = false;
  return run_program(
    argc, argv, program,
    [&](const Environment &env, const SDPB_App_Parameters &p) {
      return answer_requests(env, p.sdp_path, matrix_label, p.parameters,
                             replies);
    });
}
