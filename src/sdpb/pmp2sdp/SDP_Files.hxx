#pragma once

#include "Block_File_Format.hxx"
#include "Dual_Constraint_Group.hxx"
#include "Output_SDP/Output_SDP.hxx"
#include "sdpb/sdpb_util/Problem_Record.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstdint>
#include <filesystem>
#include <optional>
#include <ostream>
#include <string>
#include <vector>

// The files of an SDP directory, but for its blocks' data
// (write_block_data.hxx) and pmp_info.json (write_pmp_info_json.hxx)

namespace Sdpb
{
// Their paths in the directory sdp
std::filesystem::path control_path(const std::filesystem::path &sdp);
std::filesystem::path objectives_path(const std::filesystem::path &sdp);
std::filesystem::path pmp_info_path(const std::filesystem::path &sdp);
std::filesystem::path normalization_path(const std::filesystem::path &sdp);
std::filesystem::path
block_info_path(const std::filesystem::path &sdp, size_t block_index);
std::filesystem::path
block_data_path(const std::filesystem::path &sdp, size_t block_index,
                Block_File_Format format);

// Sizes of the files, before compression
struct SDP_File_Sizes
{
  size_t control = 0, objectives = 0, pmp_info = 0;
  std::optional<size_t> normalization;
  // For each block; 0 for the files that this rank did not write
  std::vector<size_t> block_info, block_data;

  explicit SDP_File_Sizes(const size_t num_blocks)
      : block_info(num_blocks, 0), block_data(num_blocks, 0)
  {}
};

// blocks_with_scaling_factors: for an SDP in a working basis, the blocks that
// have "startMeasureFactors" in pmp_info.json, also if there are none. So a
// reader can tell a block without them from one whose factors are missing.
void write_control_json(
  std::ostream &output_stream, const Output_SDP &sdp,
  const std::optional<std::vector<size_t>> &blocks_with_scaling_factors,
  const Problem_Record &problem);

void write_objectives_json(std::ostream &output_stream,
                           const BigFloat &objective_const,
                           const std::vector<BigFloat> &dual_objective_b);

// eliminated_component: see Output_SDP; none for a program that is not an SDP
void write_normalization_json(std::ostream &output_stream,
                              const std::vector<BigFloat> &normalization,
                              const std::optional<size_t> &eliminated_component
                              = std::nullopt);

void write_block_info_json(std::ostream &output_stream,
                           const Dual_Constraint_Group &group);
}
