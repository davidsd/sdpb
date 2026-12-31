#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "sdpb/sdp_solve/SDP_Source.hxx"
#include "sdpb/sdpb_util/Environment.hxx"

#include <filesystem>

namespace Sdpb
{
// What the sdpb program does after parsing its command line: solves an SDP,
// writes the files that the parameters ask for (by default none) and returns
// the result.
//
// warm_start: start from its x, X, y and Y, as from a checkpoint. If the SDP
// has changed, don't use a converged solution: the solve can take more
// iterations than without a warm start, or fail. Use one with a large duality
// gap, e.g. of a solve with solver.duality_gap_threshold = 1e-2.
// The precision and the process owning each block must match the first solve.
// The SDP must have the same block sizes and the same number of variables (N;
// for SDPA the length of x). *warm_start isn't changed, it can start other
// solves too. Not together with solver.checkpoint_in.
//
// Collective over all processes, with the same arguments. The threads of each
// process share its work: start few processes, e.g. one per socket. The
// program sets the precision first:
// Environment::set_precision(parameters.solver.precision).
// An exception may be thrown on some processes only: the program then ends with
// MPI_Abort.
Solution
solve(const Environment &env, const SDP_Source &source,
      const SDPB_Parameters &parameters, const Solution *warm_start = nullptr);
// sdp_path: a directory or zip file written by pmp2sdp
Solution
solve(const Environment &env, const std::filesystem::path &sdp_path,
      const SDPB_Parameters &parameters, const Solution *warm_start = nullptr);

namespace Sdpa
{
// sdp_path is an SDPA file.
Solution
solve(const Environment &env, const std::filesystem::path &sdp_path,
      const SDPB_Parameters &parameters, const Solution *warm_start = nullptr);
}
}
