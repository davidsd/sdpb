#include "write_to_zip.hxx"
#include "SDP_Files.hxx"
#include "Archive_Writer.hxx"

#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/gzip.hpp>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
void archive_gzipped_file(const fs::path &path, const int64_t &num_bytes,
                          Archive_Writer &writer)
{
  boost::iostreams::filtering_stream<boost::iostreams::input> input_stream;
  input_stream.push(boost::iostreams::gzip_decompressor());
  input_stream.push(boost::iostreams::file_source(path.string()));

  writer.write_entry(Archive_Entry(path, num_bytes), input_stream);
}
}

void
write_to_zip(const fs::path &output_path, const Output_SDP &sdp,
             const Block_File_Format output_format, const fs::path &temp_dir,
             const size_t num_control_bytes,
             const size_t num_objectives_bytes,
             const size_t num_pmp_info_bytes,
             const std::optional<size_t> num_normalization_bytes,
             const std::vector<size_t> &block_info_sizes,
             const std::vector<size_t> &block_data_sizes, Timers &timers)
{
  // write all files to sdp.zip archive
  Scoped_Timer zip_timer(timers, "zip");
  Archive_Writer writer(output_path);
  // control.json
  {
    Scoped_Timer control_timer(timers, "control");
    auto control_path = get_control_path(temp_dir);
    archive_gzipped_file(control_path, num_control_bytes, writer);
    fs::remove(control_path);
  }
  // objectives.json
  {
    Scoped_Timer objectives_timer(timers, "objectives");
    auto objectives_path = get_objectives_path(temp_dir);
    archive_gzipped_file(objectives_path, num_objectives_bytes, writer);
    fs::remove(objectives_path);
  }
  // pmp_info.json
  {
    Scoped_Timer objectives_timer(timers, "pmp_info");
    auto pmp_info_path = get_pmp_info_path(temp_dir);
    archive_gzipped_file(pmp_info_path, num_pmp_info_bytes, writer);
    fs::remove(pmp_info_path);
  }
  // normalization.json
  if(num_normalization_bytes.has_value())
    {
      Scoped_Timer normalization_timer(timers, "normalization");
      auto normalization_path = get_normalization_path(temp_dir);
      archive_gzipped_file(normalization_path,
                           num_normalization_bytes.value(), writer);
      fs::remove(normalization_path);
    }

  // block_info_XXX.json
  {
    Scoped_Timer block_info_timer(timers, "block_info");

    // We add block_info before all block_data,
    // so that SDPB can read them fast and skip the rest of archive
    for(size_t block_index = 0; block_index != sdp.num_blocks; ++block_index)
      {
        Scoped_Timer index_timer(timers, std::to_string(block_index));
        const auto block_info_path
          = get_block_info_path(temp_dir, block_index);
        archive_gzipped_file(block_info_path,
                             block_info_sizes.at(block_index), writer);
        fs::remove(block_info_path);
      }
  }
  // block_data_XXX.bin (or .json)
  {
    Scoped_Timer block_data_timer(timers, "block_data");
    for(size_t block_index = 0; block_index != sdp.num_blocks; ++block_index)
      {
        Scoped_Timer index_timer(timers, std::to_string(block_index));
        const auto block_data_path
          = get_block_data_path(temp_dir, block_index, output_format);
        archive_gzipped_file(block_data_path,
                             block_data_sizes.at(block_index), writer);
        fs::remove(block_data_path);
      }
  }
}
}
