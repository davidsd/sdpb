#pragma once

#include "write_sdp.hxx"

namespace Sdpb
{
std::filesystem::path
get_block_info_path(const std::filesystem::path &temp_dir, size_t block_index);
std::filesystem::path
get_block_data_path(const std::filesystem::path &temp_dir, size_t block_index,
                    Block_File_Format format);
std::filesystem::path get_control_path(const std::filesystem::path &temp_dir);
std::filesystem::path
get_objectives_path(const std::filesystem::path &temp_dir);
std::filesystem::path get_pmp_info_path(const std::filesystem::path &temp_dir);
std::filesystem::path
get_normalization_path(const std::filesystem::path &temp_dir);
void check_sdp_directory(const std::filesystem::path &temp_dir,
                         size_t num_blocks, Block_File_Format output_format,
                         const size_t num_control_bytes,
                         const size_t num_objectives_bytes,
                         const size_t num_pmp_info_bytes,
                         const std::optional<size_t> num_normalization_bytes,
                         const std::vector<size_t> &block_info_sizes,
                         const std::vector<size_t> &block_data_sizes,
                         Timers &timers);
}
