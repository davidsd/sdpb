#pragma once

#include "Block_Info.hxx"
#include "Constraint_Matrix.hxx"
#include "sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>
#include <optional>

namespace Sdpb
{
namespace Sdpa
{
// minimize sum_{i=1}^m c_i x_i
// s.t. X = sum_{i=1}^m F_i x_i - F_0 is positive semidefinite.
// Matrices F_i have block diagonal structure
struct SDP
{
  // For each local block, matrices F_1, ... F_m in variable order.
  std::vector<std::vector<Constraint_Matrix>> sdp_blocks_F;

  // F_1, ... F_m for the block that this process shares but doesn't own, see
  // Block_Info::shared_block. Empty without such a block.
  std::optional<std::vector<Constraint_Matrix>> shared_block_F;

  Block_Diagonal_Matrix sdp_block_F_0;

  // c_1..c_m, a vector of length m
  // It is duplicated amongst all the blocks.
  Matrix primal_objective_c;

  // Constant c_0 added to objective function
  BigFloat objective_const;

  SDP(const std::filesystem::path &sdp_path, const Block_Info &block_info,
      Timers &timers);

  [[nodiscard]] size_t primal_dimension() const;

  // For symmetric Y, the local part of Tr(F_i Y) for all i.
  [[nodiscard]] Matrix local_traces(const Block_Diagonal_Matrix &Y) const;
  // Same terms with their absolute values, for the rounding errors.
  [[nodiscard]] Matrix
  local_trace_magnitudes(const Block_Diagonal_Matrix &Y) const;
};
}
}
