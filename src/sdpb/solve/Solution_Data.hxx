#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/sdp_solve/Block_Info.hxx"

#include "sdpb/sdpa_solve/Block_Info.hxx"
#include "sdpb/sdpa_solve/SDP_Solver/Solver_State.hxx"

#include <vector>

namespace Sdpb
{
// The parts of a Solution that belong to one process each
struct Solution_Data
{
  mp_bitcnt_t precision;
  size_t dual_dimension;
  Block_Info block_info;
  // One matrix per local block
  std::vector<Matrix> x;
  // Two matrices (parity 0, 1) per local block
  std::vector<Matrix> X, Y;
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
