#pragma once

// A general matrix with the same vertical distribution as
// Block_Diagonal_Matrix
//
//    ( M_0 )
// M =( M_1 )
//    ( M_2 )
//    ( ... )
//
// The blocks are not, in general, square.  This allows us to compute
// solutions for each block independently.
//
// In practice this is the free variable matrix B or P = L^{-1} B. Many of
// their entries are zero, and the blocks do not store most of those.

#include "sdpb/matrix/Staircase_Matrix.hxx"

namespace Sdpb
{
struct Block_Matrix
{
  std::vector<Staircase_Matrix> blocks;
};
}
