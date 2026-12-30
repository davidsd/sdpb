#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/matrix/Staircase_Matrix.hxx"
#include "sdpb/pmp2sdp/Block_File_Format.hxx"
#include "sdpb/sdp_solve/SDP_Source.hxx"

#include <array>

namespace Sdpb
{
// Reads a file of pmp2sdp
SDP_Block read_block(std::istream &block_stream, Block_File_Format format);

// The parts of an SDP that belong to one block
struct SDP_Block_Data
{
  Staircase_Matrix constraint_matrix;
  Matrix primal_objective_c;

  std::array<Matrix, 2> bilinear_bases;
  std::array<Matrix, 2> bases_blocks;

  // dim: the block's index r (or s) in (j,r,s,k) runs from 0 to dim - 1
  SDP_Block_Data(SDP_Block block, size_t dim);

  // Allow move and prohibit copy

  SDP_Block_Data(const SDP_Block_Data &other) = delete;
  SDP_Block_Data(SDP_Block_Data &&other) = default;
  SDP_Block_Data &operator=(const SDP_Block_Data &other) = delete;
  SDP_Block_Data &operator=(SDP_Block_Data &&other) = default;
};
}
