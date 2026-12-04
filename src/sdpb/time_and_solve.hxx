#pragma once

#include "create_block_info.hxx"
#include "solve.hxx"
#include "write_timing.hxx"
#include "sdpb_util/Timers/Timers.hxx"
#include "sdpb_util/Environment.hxx"
#include "SDPB_Parameters.hxx"
#include "sdp_solve/Block_Info/block_costs.hxx"
#include "sdp_solve/Block_Info/read_block_info.hxx"

#include <chrono>
#include <filesystem>
#include <functional>
#include <limits>
#include <type_traits>

// solve_after_timing (optional): called with the final block_info and
// parameters instead of the solve (resident mode, sdpb --controlDir).
template <class TSolver>
void time_and_solve(
  const Environment &env, SDPB_Parameters parameters,
  const std::chrono::time_point<std::chrono::high_resolution_clock> &start_time,
  const std::function<void(const typename TSolver::Block_Info_Type &,
                           const SDPB_Parameters &)> &solve_after_timing
  = {})
{
  namespace fs = std::filesystem;
  const auto block_timings_path = get_block_timings_path(parameters);
  // With no block map (none in the checkpoint folder or the SDP) and no binary checkpoint to load, a call on several
  // ranks distributes the blocks by map from block sizes, and writes
  // it to its checkpoint folder for the calls and rungs that load from there.
  // A timing run would cost 2 iterations, and no two timed calls distribute
  // the blocks alike, so no two would be bit-identical; on a large Ising
  // problem the size map gave the measured map's iteration time. One rank,
  // or a legacy binary checkpoint (checkpoint.0) with no map
  // beside it: the layout from block dimensions, as before. SDPA input (its
  // own Block_Info, the SDP a file, not a pmp2sdp folder): its layout from
  // block dimensions, also with no timing run.
  constexpr bool pmp_sdp
    = std::is_same_v<typename TSolver::Block_Info_Type, ::Block_Info>;
  const bool size_map
    = pmp_sdp && El::mpi::Size(El::mpi::COMM_WORLD) > 1
      && block_timings_path.empty()
      && !exists(parameters.solver.checkpoint_in / "checkpoint.0");
  auto block_info = [&] {
    if(!size_map)
      return create_block_info<TSolver>(env, parameters, block_timings_path);
    std::vector<size_t> dimensions, num_points;
    read_block_info(parameters.sdp_path, dimensions, num_points);
    const auto costs = block_costs_from_sizes(
      dimensions, num_points, read_dual_dimension(env, parameters.sdp_path));
    El::Matrix<int32_t> map(costs.size(), 1);
    for(size_t block = 0; block < costs.size(); ++block)
      {
        ASSERT(costs[block] <= size_t(std::numeric_limits<int32_t>::max()),
               "block ", block, ": size-map cost ", costs[block],
               " does not fit block_timings' int32");
        map(block, 0) = costs[block];
      }
    if(parameters.verbosity >= Verbosity::regular && El::mpi::Rank() == 0)
      El::Output("No block map given: blocks distributed by their sizes, "
                 "written to ",
                 parameters.solver.checkpoint_out / "block_timings");
    // Every rank has looked for a block_timings (get_block_timings_path)
    // before rank 0 writes one, by default into the folder they looked in:
    // without this barrier a rank that looks after the write takes the
    // given-map branch and the ranks part ways (a hang, seen in full CTest
    // runs on a loaded machine).
    El::mpi::Barrier(El::mpi::COMM_WORLD);
    write_block_timings(parameters.solver.checkpoint_out, map,
                        parameters.verbosity);
    El::mpi::Barrier(El::mpi::COMM_WORLD);
    return create_block_info<TSolver>(env, parameters, map);
  }();
  if(!block_timings_path.empty()
          && block_timings_path
               != (parameters.solver.checkpoint_out / "block_timings"))
    {
      if(El::mpi::Rank() == 0)
        {
          create_directories(parameters.solver.checkpoint_out);
          copy_file(block_timings_path,
                    parameters.solver.checkpoint_out / "block_timings",
                    fs::copy_options::overwrite_existing);
        }
    }
  if(solve_after_timing)
    {
      solve_after_timing(block_info, parameters);
      return;
    }
  El::Matrix<int32_t> block_timings_ms;
  Timers timers(env, parameters.verbosity);
  solve<TSolver>(block_info, parameters, env, start_time, timers,
                 block_timings_ms);
}
