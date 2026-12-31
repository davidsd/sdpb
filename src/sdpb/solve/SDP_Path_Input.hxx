#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "sdpb/sdp_solve/sdp_solve.hxx"
#include "sdpb/sdpa_solve/sdpa_solve.hxx"
#include "sdpb/sdpb_util/Environment.hxx"

#include <deque>
#include <filesystem>
#include <optional>

namespace Sdpb
{
// An input tells solve_once() where the problem comes from: it makes
// Block_Info and the SDP. This one reads a file or directory.
struct SDP_Path_Input
{
  using Solution = Sdpb::Solution;

  const std::filesystem::path &sdp_path;

  [[nodiscard]] Block_Info
  create_block_info(const Environment &env, const Verbosity &verbosity) const
  {
    return Block_Info::create(env, sdp_path, verbosity);
  }

  // Not collective
  [[nodiscard]] SDP read_sdp(const Block_Info &block_info, Timers &timers)
  {
    return SDP(sdp_path, block_info, timers);
  }
};

// Borrow the blocks for the duration of solve_once().
struct SDP_Reference
{
  using Solution = Sdpb::Solution;
  const std::filesystem::path &sdp_path;
  const Block_Info &blocks;
  SDP &sdp;
  std::deque<std::filesystem::path> &written_checkpoints;

  [[nodiscard]] const Block_Info &
  create_block_info(const Environment &, Verbosity) const
  {
    return blocks;
  }
};

// Overload the collective read_sdp in solve_once.hxx. Returning a reference
// here keeps the loaded blocks in place and skips both I/O and the collective.
inline SDP &read_sdp(SDP_Reference &input, const Block_Info &, Timers &)
{
  return input.sdp;
}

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

  // Not collective
  [[nodiscard]] SDP read_sdp(const Block_Info &block_info, Timers &timers)
  {
    return SDP(sdp_path, block_info, timers);
  }
};
}
}
