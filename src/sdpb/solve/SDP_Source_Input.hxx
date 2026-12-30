#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "sdpb/sdp_solve/SDP_Source.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <filesystem>
#include <optional>
#include <vector>

namespace Sdpb
{
// Collective.
inline bool same_on_all_ranks(const std::vector<size_t> &values)
{
  size_t root_size = values.size();
  mpi::Broadcast(root_size, 0);
  auto root_values = values;
  root_values.resize(root_size);
  mpi::Broadcast(root_values.data(), root_size, 0);
  const int same = values == root_values;
  return mpi::AllReduce(same, mpi::MIN) != 0;
}

// An SDP_Source as the input of solve_once(), see SDP_Path_Input
class SDP_Source_Input
{
public:
  using Solution = Sdpb::Solution;

  // None
  const std::filesystem::path sdp_path;

  // Collective. If the block sizes or the lengths of the
  // objective's vectors are invalid, it throws on all of them.
  explicit SDP_Source_Input(const SDP_Source &source) : source(source)
  {
    rethrow_on_all_processes("Reading the sizes of an SDP_Source", [&] {
      objective = source.objective();
      for(const auto &size : source.block_sizes())
        {
          dimensions.push_back(size.dim);
          num_points.push_back(size.num_points);
        }
    });

    const size_t N = objective.b.size();
    const auto &normalization = objective.normalization;
    // Otherwise processes would wait for each other forever
    std::vector<size_t> sizes{N, normalization.has_value(),
                              normalization ? normalization->size() : 0};
    sizes.insert(sizes.end(), dimensions.begin(), dimensions.end());
    sizes.insert(sizes.end(), num_points.begin(), num_points.end());
    SDPB_ASSERT(same_on_all_ranks(sizes),
                "SDP_Source: block_sizes() or the lengths of the vectors in "
                "objective() differ between processes");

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

  [[nodiscard]] Block_Info
  create_block_info(const Environment &, const Verbosity &verbosity) const
  {
    return Block_Info::create(dimensions, num_points, objective.b.size(),
                              verbosity);
  }

  // Not collective
  [[nodiscard]] SDP read_sdp(const Block_Info &block_info, Timers &timers)
  {
    return SDP(source, objective, block_info, timers);
  }

private:
  const SDP_Source &source;
  SDP_Objective objective;
  // Of the blocks
  std::vector<size_t> dimensions, num_points;
};
}
