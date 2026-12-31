#pragma once

#include "sdpb/sdpb_util/Timers/Timers.hxx"
#include "sdpb/sdpb_util/BuildString.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <filesystem>

namespace Sdpb
{
// Collective.
inline void write_profiling(const std::filesystem::path &checkpoint_out,
                            const Timers &timers)
{
  namespace fs = std::filesystem;
  if(checkpoint_out.empty())
    return;
  // Write profiling for each rank to ck.profiling/profiling.{rank}
  fs::path parent_dir = checkpoint_out.string() + ".profiling";

  // Move old profiling data to ck.profiling.0/, before any process writes
  rethrow_on_all_processes("Moving old profiling data", [&] {
    if(mpi::Rank() != 0 || !fs::exists(parent_dir))
      return;
    for(size_t index = 0; index < std::numeric_limits<size_t>::max(); ++index)
      {
        const fs::path backup_dir
          = parent_dir.string() + "." + std::to_string(index);
        if(!fs::exists(backup_dir))
          {
            Output("Move old ", parent_dir, " to ", backup_dir);
            fs::rename(parent_dir, backup_dir);
            break;
          }
      }
  });
  timers.write_profile(parent_dir
                       / ("profiling." + std::to_string(mpi::Rank())));
}
}
