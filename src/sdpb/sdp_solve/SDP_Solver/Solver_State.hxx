#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Vector.hxx"
#include "sdpb/sdpb_util/Problem_Record.hxx"

#include <optional>

namespace Sdpb
{
// What another solve needs to go on from here: the members of SDP_Solver that
// a checkpoint has. y is the same on all processes.
struct Solver_State
{
  Block_Vector x;
  Paired_Block_Diagonal_Matrix X;
  Matrix y;
  Paired_Block_Diagonal_Matrix Y;
  // What they refer to, if it is known
  std::optional<Problem_Record> problem;
};
}
