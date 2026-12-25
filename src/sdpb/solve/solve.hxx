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
// the result. With several ranks, and no file block_timings in the SDP's
// directory or in solver.checkpoint_in (nor an old checkpoint, checkpoint.0),
// it first does two iterations to measure the blocks, distributes them again
// and starts anew.
//
// warm_start: start from its x, X, y and Y, as from a checkpoint. If the SDP
// has changed, don't use a converged solution: the solve can take more
// iterations than without a warm start, or fail. Use one with a large duality
// gap, e.g. of a solve with solver.duality_gap_threshold = 1e-2.
// The SDP must have the same block sizes and the same number of variables (N;
// for SDPA the length of x), and proc_granularity must be the same: the blocks
// stay on the same ranks (no timing run). If this solve writes a checkpoint,
// and the SDP's directory has block_timings, they must give the same
// distribution of the blocks. *warm_start isn't changed, it can start other
// solves too. Not together with solver.checkpoint_in.
//
// Collective over all ranks, with the same arguments. The program sets the
// precision first: Environment::set_precision(parameters.solver.precision).
// An exception may be thrown on some ranks only: the program then ends with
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
// The same for a file in SDPA format (.dat, .dat-s, .dat.gz or .dat-s.gz)
Solution
solve(const Environment &env, const std::filesystem::path &sdp_path,
      const SDPB_Parameters &parameters, const Solution *warm_start = nullptr);
}
}
