#pragma once

#include "sdpb/sdp_solve/Block_Info.hxx"
#include "sdpb/sdp_solve/SDP_Solver/Solver_State.hxx"
#include "sdpb/sdp_solve/to_original_basis.hxx"
#include "sdpb/sdpa_solve/Block_Info.hxx"
#include "sdpb/sdpa_solve/SDP_Solver/Solver_State.hxx"

#include <optional>

namespace Sdpb
{
// The parts of a Solution that solve() needs again
struct Solution_Data
{
  mp_bitcnt_t precision;
  Block_Info block_info;
  // As the solver had it: y refers to the SDP, not to its input
  Solver_State state;
  // On rank 0, if the SDP was written in another basis than its input
  std::optional<Original_Functional> original_functional;
  bool cold_start;
  // The last factor loss and cancellation, available to the oracle when
  // continuing from this point with only the OPE region changed.
  Direction_Accuracy last_direction_accuracy;
};

namespace Sdpa
{
struct Solution_Data
{
  mp_bitcnt_t precision;
  Block_Info block_info;
  Solver_State state;
};
}
}
