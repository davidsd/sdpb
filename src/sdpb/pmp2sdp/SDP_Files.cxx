#include "SDP_Files.hxx"

namespace Sdpb
{
namespace fs = std::filesystem;

fs::path get_block_info_path(const fs::path &temp_dir, size_t block_index)
{
  return temp_dir / El::BuildString("block_info_", block_index, ".json");
}

fs::path get_block_data_path(const fs::path &temp_dir, size_t block_index,
                             Block_File_Format format)
{
  std::string name = El::BuildString("block_data_", block_index);
  switch(format)
    {
    case Block_File_Format::json: name += ".json"; break;
    case Block_File_Format::bin: name += ".bin"; break;
    default: SDPB_RUNTIME_ERROR("Unsupported Block_File_Format: ", format);
    }
  return temp_dir / name;
}

fs::path get_control_path(const fs::path &temp_dir)
{
  return temp_dir / "control.json";
}
fs::path get_objectives_path(const fs::path &temp_dir)
{
  return temp_dir / "objectives.json";
}
fs::path get_pmp_info_path(const fs::path &temp_dir)
{
  return temp_dir / "pmp_info.json";
}
fs::path get_normalization_path(const fs::path &temp_dir)
{
  return temp_dir / "normalization.json";
}

namespace
{
void check_file_size(const fs::path &file_path, const size_t expected_size)
{
  SDPB_ASSERT_EQUAL(file_size(file_path), expected_size, SDPB_DEBUG_STRING(file_path));
}
}

void check_sdp_directory(const fs::path &temp_dir, size_t num_blocks,
                         Block_File_Format output_format,
                         const size_t num_control_bytes,
                         const size_t num_objectives_bytes,
                         const size_t num_pmp_info_bytes,
                         const std::optional<size_t> num_normalization_bytes,
                         const std::vector<size_t> &block_info_sizes,
                         const std::vector<size_t> &block_data_sizes,
                         Timers &timers)
{
  Scoped_Timer timer(timers, "check_sdp_dir");
  if(El::mpi::Rank() != 0)
    return;

  // Check
  {
    Scoped_Timer file_count_timer(timers, "file_count");
    size_t file_count = 0;
    for([[maybe_unused]] const auto &it : fs::directory_iterator(temp_dir))
      {
        ++file_count;
      }
    // control.json + objectives.json + pmp_info.json + (block_info_XXX + block_data_XXX)
    size_t expected_file_count = 3 + 2 * num_blocks;
    // + optional normalization.json
    if(num_normalization_bytes.has_value())
      expected_file_count += 1;
    SDPB_ASSERT_EQUAL(file_count, expected_file_count, temp_dir,
                 " contains wrong number of files.");
  }

  {
    Scoped_Timer file_sizes_timer(timers, "file_sizes");
    check_file_size(get_control_path(temp_dir), num_control_bytes);
    check_file_size(get_objectives_path(temp_dir), num_objectives_bytes);
    check_file_size(get_pmp_info_path(temp_dir), num_pmp_info_bytes);
    if(num_normalization_bytes.has_value())
      {
        check_file_size(get_normalization_path(temp_dir),
                        num_normalization_bytes.value());
      }
    for(size_t i = 0; i < num_blocks; ++i)
      {
        check_file_size(get_block_info_path(temp_dir, i),
                        block_info_sizes.at(i));
        check_file_size(get_block_data_path(temp_dir, i, output_format),
                        block_data_sizes.at(i));
      }
  }
}
}
