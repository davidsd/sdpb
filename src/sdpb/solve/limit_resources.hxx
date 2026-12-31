#pragma once

#include "SDPB_Parameters.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/matrix/resources.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

namespace Sdpb
{
// How many threads and how much memory the solver's matrices may use
inline Thread_Limit
limit_resources(const Environment &env, const SDPB_Parameters &parameters)
{
  size_t bytes;
  rethrow_on_all_processes("Resolving maxMemory", [&] {
    bytes = parameters.solver.max_memory.limit_or_infinite();
  });
  set_matrix_memory_limit(bytes / env.comm_shared_mem.Size());
  return Thread_Limit(env.num_threads());
}
}
