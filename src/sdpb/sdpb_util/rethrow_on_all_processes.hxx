#pragma once

#include "BuildString.hxx"
#include "assert.hxx"
#include "mpi.hxx"

#include <iostream>
#include <string>

namespace Sdpb
{
// Runs action(), which must not make collective calls, on each process
// of comm.
// If it throws on some processes, throws on all of them, with the message
// of the first one. So no process waits in the next collective call for
// a process that has failed.
// Collective.
template <class Action>
void rethrow_on_all_processes(const std::string &action_name,
                              const Action &action,
                              const mpi::Comm &comm = mpi::COMM_WORLD)
{
  const int rank = mpi::Rank(comm);
  const int num_ranks = mpi::Size(comm);

  std::string error;
  try
    {
      action();
    }
  catch(const std::exception &e)
    {
      error
        = BuildString(action_name, " failed on rank=", rank, ": ", e.what());
    }

  const int first_failed_rank
    = mpi::AllReduce(error.empty() ? num_ranks : rank, mpi::MIN, comm);
  if(first_failed_rank == num_ranks)
    return;

  // The other messages would be lost
  if(!error.empty() && rank != first_failed_rank)
    std::cerr << error << std::endl;

  mpi::Broadcast(error, first_failed_rank, comm);
  SDPB_RUNTIME_ERROR(error);
}
}
