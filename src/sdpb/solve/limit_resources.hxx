#pragma once

#include "sdpb/sdp_solve/Solver_Parameters/Memory_Limit.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/matrix/resources.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

namespace Sdpb
{
// How many threads and how much memory the solver's matrices may use
inline Thread_Limit
limit_resources(const Environment &env, const Memory_Limit &max_memory)
{
  size_t bytes;
  rethrow_on_all_processes("Resolving maxMemory",
                           [&] { bytes = max_memory.limit_or_infinite(); });
  set_matrix_memory_limit(bytes / env.comm_shared_mem.Size());
  return Thread_Limit(env.num_threads());
}
}
