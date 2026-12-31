#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"

namespace Sdpb
{
namespace Sdpa
{
// What another solve needs to go on from here: the members of SDP_Solver that
// a checkpoint has. x is the same on all processes.
struct Solver_State
{
  Matrix x;
  Block_Diagonal_Matrix X, Y;
};
}
}
