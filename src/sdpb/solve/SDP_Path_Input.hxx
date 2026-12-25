#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "sdpb/sdp_solve/Block_Info/read_block_info.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpa_solve/parse_sdpa/parse_sdpa.hxx"
#include "sdpb/sdpa_solve/sdpa_solve.hxx"
#include "sdpb/sdpb_util/Environment.hxx"

#include <El.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace Sdpb
{
inline bool has_dimensions_of(const std::filesystem::path &sdp_path,
                              const Block_Info &block_info)
{
  std::vector<size_t> dimensions, num_points;
  read_block_info(sdp_path, dimensions, num_points);
  return dimensions == block_info.dimensions
         && num_points == block_info.num_points;
}
inline bool has_dimensions_of(const std::filesystem::path &sdp_path,
                              const Sdpa::Block_Info &block_info)
{
  const auto structure = Sdpa::read_block_structure(sdp_path);
  return structure.solver_block_sizes == block_info.block_dimensions
         && structure.m_dim == block_info.primal_dimension;
}

// An input tells time_and_solve() where the problem comes from: it makes the
// block layout and the SDP. This one reads a file or directory.
template <class TSolver, class TSolution> struct SDP_Path_Input
{
  using Solver = TSolver;
  using Solution = TSolution;
  using Block_Info = typename TSolver::Block_Info_Type;
  using SDP = typename TSolver::SDP_Type;

  const std::filesystem::path &sdp_path;

  // sdpDir in checkpoint.json
  [[nodiscard]] std::string name() const { return sdp_path.string(); }

  // The user can put block_timings into the SDP
  [[nodiscard]] std::filesystem::path block_timings_path() const
  {
    return sdp_path / "block_timings";
  }

  // block_timings: a file (empty: none) or a column in ms
  template <class TBlock_Timings>
  [[nodiscard]] Block_Info
  create_block_info(const Environment &env,
                    const TBlock_Timings &block_timings,
                    const SDPB_Parameters &parameters) const
  {
    return Block_Info::create(env, sdp_path, block_timings,
                              parameters.proc_granularity,
                              parameters.verbosity);
  }

  // Whether the dimensions in block_info are those of this SDP: the sizes of
  // the blocks and, for SDPA, the number of variables
  [[nodiscard]] bool has_dimensions_of(const Block_Info &block_info) const
  {
    return Sdpb::has_dimensions_of(sdp_path, block_info);
  }

  [[nodiscard]] SDP read_sdp(const Block_Info &block_info,
                             const El::Grid &grid, Timers &timers) const
  {
    return SDP(sdp_path, block_info, grid, timers);
  }
};
}
