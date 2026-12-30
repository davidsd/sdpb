#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Vector.hxx"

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
};
}
