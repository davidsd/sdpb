#include "write_to_zip.hxx"

#include "Archive_Writer.hxx"

#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>

#include <string>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
void move_gzipped_file(const fs::path &path, const size_t num_bytes,
                       Archive_Writer &writer)
{
  {
    boost::iostreams::filtering_stream<boost::iostreams::input> input_stream;
    input_stream.push(boost::iostreams::gzip_decompressor());
    input_stream.push(boost::iostreams::file_source(path.string()));

    writer.write_entry(Archive_Entry(path, num_bytes), input_stream);
  }
  fs::remove(path);
}
}

void write_to_zip(const fs::path &zip_path, const fs::path &sdp,
                  const Block_File_Format format, const SDP_File_Sizes &sizes,
                  Timers &timers)
{
  Scoped_Timer zip_timer(timers, "zip");
  Archive_Writer writer(zip_path);
  move_gzipped_file(control_path(sdp), sizes.control, writer);
  move_gzipped_file(objectives_path(sdp), sizes.objectives, writer);
  move_gzipped_file(pmp_info_path(sdp), sizes.pmp_info, writer);
  if(sizes.normalization.has_value())
    move_gzipped_file(normalization_path(sdp), sizes.normalization.value(),
                      writer);

  const size_t num_blocks = sizes.block_info.size();
  // We add block_info before all block_data,
  // so that SDPB can read them fast and skip the rest of archive
  {
    Scoped_Timer block_info_timer(timers, "block_info");
    for(size_t block_index = 0; block_index != num_blocks; ++block_index)
      {
        Scoped_Timer index_timer(timers, std::to_string(block_index));
        move_gzipped_file(block_info_path(sdp, block_index),
                          sizes.block_info.at(block_index), writer);
      }
  }
  {
    Scoped_Timer block_data_timer(timers, "block_data");
    for(size_t block_index = 0; block_index != num_blocks; ++block_index)
      {
        Scoped_Timer index_timer(timers, std::to_string(block_index));
        move_gzipped_file(block_data_path(sdp, block_index, format),
                          sizes.block_data.at(block_index), writer);
      }
  }
}
}
