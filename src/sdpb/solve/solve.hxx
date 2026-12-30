#pragma once

#include "SDPB_Parameters.hxx"
#include "Loaded_SDP.hxx"
#include "Solution.hxx"
#include "sdpb/sdp_solve/SDP_Source.hxx"
#include "sdpb/sdpb_util/Environment.hxx"

#include <filesystem>
#include <optional>

namespace Sdpb
{
// What the sdpb program does after parsing its command line: solves an SDP,
// writes the files that the parameters ask for (by default none) and returns
// the result.
//
// Reserve out.txt and out.json for the solver. Both are removed at entry.
// Use distinct output, checkpoint and start directories. The checkpoint
// can be a subdirectory of the output, and the start can be the checkpoint
// itself, its higher_precision/iterate directory or a separate subtree
// that the checkpoint writer leaves alone.
//
// warm_start: start from its x, X, y and Y, as from a checkpoint. The caller
// can change y (for SDPA x), in the same way on every process, unless the SDP
// is written in a working basis. If the SDP has changed, don't use a converged
// solution: the solve can take more iterations than without a warm start, or
// fail. Use one with a large duality gap, e.g. of a solve with
// solver.duality_gap_threshold = 1e-2.
// Each block must belong to the same process as in the first solve.
// The SDP must have the same block sizes and the same number of variables (N;
// for SDPA the length of x), and the precision must be the same. solve() takes
// the solution over, so that X and Y are in memory only once: give it with
// std::move(), or give Solution::copy() if it starts other solves too. Not
// together with solver.checkpoint_in.
//
// Collective over all processes, with the same arguments. The threads of each
// process share its work: start few processes, e.g. one per socket. The
// program sets the precision first:
// Environment::set_precision(parameters.solver.precision).
//
// If a parameter or the SDP is wrong, all processes throw. Another exception
// may be thrown on some of them only: the program then ends with MPI_Abort.
Solution solve(const Environment &env, const SDP_Source &source,
               const SDPB_Parameters &parameters,
               std::optional<Solution> warm_start = std::nullopt);
// sdp_path: a directory or zip file written by pmp2sdp
Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters,
               std::optional<Solution> warm_start = std::nullopt);

// Several solves with an SDP that is read once
Solution solve(const Environment &env, Loaded_SDP &sdp,
               const SDPB_Parameters &parameters,
               std::optional<Solution> warm_start = std::nullopt);

namespace Sdpa
{
// The same for a file in SDPA format (.dat, .dat-s, .dat.gz or .dat-s.gz)
Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters,
               std::optional<Solution> warm_start = std::nullopt);
}
}
