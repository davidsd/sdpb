#pragma once

#include "BuildString.hxx"
#include "Higher_Precision_Needed.hxx"
#include "assert.hxx"
#include "mpi.hxx"

#include <iostream>
#include <string>

namespace Sdpb
{
// Runs action(), which must not make collective calls, on each process.
// If one process throws, all throw before entering the next collective.
// A hard error takes precedence over a request for higher precision.
// Collective.
template <class Action>
void rethrow_on_all_processes(const std::string &action_name,
                              const Action &action,
                              const mpi::Comm &comm = mpi::COMM_WORLD)
{
  const int rank = mpi::Rank(comm);
  const long long num_ranks = mpi::Size(comm);

  std::string error;
  Precision_Failure_Reason reason{};
  std::optional<size_t> block;
  // One reduction, ordered by severity and then by rank.
  long long priority = 2 * num_ranks;
  try
    {
      action();
    }
  catch(const Higher_Precision_Needed &e)
    {
      priority = num_ranks + rank;
      reason = e.failure.reason;
      block = e.failure.block;
      error = e.what();
    }
  catch(const std::exception &e)
    {
      priority = rank;
      error = e.what();
    }

  const auto first = mpi::AllReduce(priority, mpi::MIN, comm);
  if(first == 2 * num_ranks)
    return;

  const int root = static_cast<int>(first % num_ranks);
  if(priority != 2 * num_ranks && rank != root)
    std::cerr << action_name << " failed on rank=" << rank << ": " << error
              << std::endl;

  mpi::Broadcast(error, root, comm);
  const auto detail
    = BuildString(action_name, " failed on rank=", root, ": ", error);
  if(first < num_ranks)
    SDPB_RUNTIME_ERROR(detail);

  int reason_index = static_cast<int>(reason);
  mpi::Broadcast(reason_index, root, comm);
  reason = static_cast<Precision_Failure_Reason>(reason_index);
  bool has_block = block.has_value();
  mpi::Broadcast(has_block, root, comm);
  if(has_block)
    {
      size_t index = block.value_or(0);
      mpi::Broadcast(index, root, comm);
      block = index;
    }
  else
    block.reset();
  throw Higher_Precision_Needed(reason, block, detail);
}
}
