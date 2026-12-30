#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpb_util/Environment.hxx"

#include "sdpb/sdpa_solve/sdpa_solve.hxx"

#include <filesystem>
#include <string>
#include <vector>

namespace Sdpb
{
// An input tells solve_once() where the problem comes from: it makes Block_Info
// and the SDP. This one reads a file or directory.
struct SDP_Path_Input
{
  using Solution = Sdpb::Solution;
  using Block_Info = Sdpb::Block_Info;

  const std::filesystem::path &sdp_path;

  // sdpDir in checkpoint.json
  [[nodiscard]] std::string name() const { return sdp_path.string(); }

  [[nodiscard]] Block_Info
  create_block_info(const Environment &env, const Verbosity &verbosity) const
  {
    return Block_Info::create(env, sdp_path, verbosity);
  }

  [[nodiscard]] SDP
  read_sdp(const Block_Info &block_info, Timers &timers) const
  {
    return SDP(sdp_path, block_info, timers);
  }
};

namespace Sdpa
{
struct SDP_Path_Input
{
  using Solution = Sdpa::Solution;

  const std::filesystem::path &sdp_path;

  [[nodiscard]] Block_Info
  create_block_info(const Environment &env, const Verbosity &verbosity) const
  {
    return Block_Info::create(env, sdp_path, verbosity);
  }

  [[nodiscard]] std::string name() const { return sdp_path.string(); }

  // Not collective
  [[nodiscard]] SDP
  read_sdp(const Block_Info &block_info, Timers &timers) const
  {
    return SDP(sdp_path, block_info, timers);
  }
};
}
}
