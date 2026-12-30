#pragma once

#include "Loaded_SDP.hxx"
#include "sdpb/sdp_solve/Block_Info.hxx"
#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdp_solve/SDP/combine_rows.hxx"

#include <deque>
#include <map>

namespace Sdpb
{
struct Loaded_SDP::Data
{
  const std::filesystem::path sdp_path;
  const mp_bitcnt_t precision;
  Block_Info block_info;
  SDP sdp;
  // The rows that were read, for the blocks of this process that
  // combine_rows() has changed, by their index in the SDP
  std::map<size_t, Block_Rows> given_rows;
  // One writer across successive requests on these same blocks.
  std::deque<std::filesystem::path> written_checkpoints{};
};
}
