#pragma once

#include "Environment.hxx"
#include "assert.hxx"
#include "Timers/Timers.hxx"

#if defined(__GLIBC__)
#include <malloc.h>
#endif

// Force libc allocator to release deallocated memory back to OS.
// See https://man7.org/linux/man-pages/man3/malloc_trim.3.html
// NB: this is glibc-only! For example, MUSL (used in alpine-based SDPB Docker image
// ) does not have such function.
// TODO: detect other libc versions providing malloc_trim() .
// node_barriers: the node's ranks trim together (sdpb). pmp2sdp trims each
// rank's heap on its own, between its reading and its conversion, where a
// barrier would make every rank wait for the node's slowest reader.
inline void malloc_trim(const Environment &env, Timers &timers,
                        const bool node_barriers = true)
{
#if defined(__GLIBC__)
  if(node_barriers)
    El::mpi::Barrier(env.comm_shared_mem);

  Scoped_Timer timer(timers, "malloc_trim");
  const bool success = malloc_trim(0);
  timer.stop();

  if(!success)
    PRINT_WARNING("rank=", El::mpi::Rank(), ": malloc_trim(0) failed.");

  if(node_barriers)
    El::mpi::Barrier(env.comm_shared_mem);
#endif
}