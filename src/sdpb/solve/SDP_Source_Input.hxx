#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "sdpb/sdp_solve/SDP_Source.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <El.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace Sdpb
{
// Collective over all ranks
inline bool same_on_all_ranks(const std::vector<size_t> &values)
{
  const auto &world = El::mpi::COMM_WORLD;
  const auto broadcast = [&world](std::vector<size_t> &v) {
    El::mpi::Broadcast(reinterpret_cast<El::byte *>(v.data()),
                       v.size() * sizeof(size_t), 0, world);
  };
  std::vector<size_t> root_size{values.size()};
  broadcast(root_size);
  std::vector<size_t> root_values(values);
  root_values.resize(root_size.front());
  broadcast(root_values);
  const int same = values == root_values;
  return El::mpi::AllReduce(same, El::mpi::MIN, world) != 0;
}

// An SDP_Source as the input of time_and_solve(), see SDP_Path_Input
class SDP_Source_Input
{
public:
  using Solver = SDP_Solver;
  using Solution = Sdpb::Solution;
  using Block_Info = Sdpb::Block_Info;
  using SDP = Sdpb::SDP;

  // Collective over all ranks. If the block sizes or the lengths of the
  // objective's vectors are invalid, it throws on all of them.
  explicit SDP_Source_Input(const SDP_Source &source)
      : source(source), objective(source.objective())
  {
    for(const auto &size : source.block_sizes())
      {
        dimensions.push_back(size.dim);
        num_points.push_back(size.num_points);
      }

    const size_t N = objective.b.size();
    const auto &normalization = objective.normalization;
    // Otherwise ranks would wait for each other forever
    std::vector<size_t> sizes{N, normalization ? normalization->size() : 0};
    sizes.insert(sizes.end(), dimensions.begin(), dimensions.end());
    sizes.insert(sizes.end(), num_points.begin(), num_points.end());
    SDPB_ASSERT(same_on_all_ranks(sizes),
                "SDP_Source: block_sizes() or the lengths of the vectors in "
                "objective() differ between ranks");

    SDPB_ASSERT(!dimensions.empty(), "SDP_Source has no blocks");
    for(size_t block = 0; block < dimensions.size(); ++block)
      SDPB_ASSERT(dimensions[block] > 0 && num_points[block] > 0,
                  "SDP_Source: block ", block, " has dim=", dimensions[block],
                  ", num_points=", num_points[block]);
    SDPB_ASSERT(N > 0, "SDP_Source: objective().b is empty");
    if(normalization.has_value())
      {
        SDPB_ASSERT(normalization->size() == N + 1,
                    "SDP_Source: objective().normalization has length ",
                    normalization->size(), ", expected N+1=", N + 1);
      }
  }

  [[nodiscard]] std::string name() const { return ""; }

  [[nodiscard]] std::filesystem::path block_timings_path() const { return {}; }

  [[nodiscard]] Block_Info
  create_block_info(const Environment &env,
                    const std::filesystem::path &block_timings_path,
                    const SDPB_Parameters &parameters) const
  {
    if(block_timings_path.empty())
      return Block_Info::create(
        env, dimensions, num_points, objective.b.size(),
        parameters.proc_granularity, parameters.verbosity);
    return Block_Info::create(env, dimensions, num_points, block_timings_path,
                              parameters.proc_granularity,
                              parameters.verbosity);
  }
  [[nodiscard]] Block_Info
  create_block_info(const Environment &env,
                    const El::Matrix<int32_t> &block_timings,
                    const SDPB_Parameters &parameters) const
  {
    return Block_Info::create(env, dimensions, num_points, block_timings,
                              parameters.proc_granularity,
                              parameters.verbosity);
  }

  [[nodiscard]] bool has_dimensions_of(const Block_Info &block_info) const
  {
    return dimensions == block_info.dimensions
           && num_points == block_info.num_points;
  }

  [[nodiscard]] SDP read_sdp(const Block_Info &block_info,
                             const El::Grid &grid, Timers &timers) const
  {
    return SDP(source, objective, block_info, grid, timers);
  }

private:
  const SDP_Source &source;
  SDP_Objective objective;
  // Of the blocks
  std::vector<size_t> dimensions, num_points;
};
}
