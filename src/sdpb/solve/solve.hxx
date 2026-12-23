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
// Collective over all ranks, with the same arguments. The program sets the
// precision first: Environment::set_precision(parameters.solver.precision).
// An exception may be thrown on some ranks only: the program then ends with
// MPI_Abort.
Solution solve(const Environment &env, const SDP_Source &source,
               const SDPB_Parameters &parameters);
// sdp_path: a directory or zip file written by pmp2sdp
Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters);

namespace Sdpa
{
// The same for a file in SDPA format (.dat, .dat-s, .dat.gz or .dat-s.gz)
Solution solve(const Environment &env, const std::filesystem::path &sdp_path,
               const SDPB_Parameters &parameters);
}
}
