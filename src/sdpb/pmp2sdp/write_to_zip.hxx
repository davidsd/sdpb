#pragma once

#include "write_sdp.hxx"

namespace Sdpb
{
void write_to_zip(const std::filesystem::path &output_path,
                  const Output_SDP &sdp, const Block_File_Format output_format,
                  const std::filesystem::path &temp_dir,
                  const size_t num_control_bytes,
                  const size_t num_objectives_bytes,
                  const size_t num_pmp_info_bytes,
                  const std::optional<size_t> num_normalization_bytes,
                  const std::vector<size_t> &block_info_sizes,
                  const std::vector<size_t> &block_data_sizes, Timers &timers);
}
