#include "read_block_data.hxx"
#include "SDP_Block_Data.hxx"
#include "sdpb/sdpb_util/Archive_Reader.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <fstream>
#include <mutex>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>

#include <fcntl.h>
#include <unistd.h>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
Block_File_Format get_block_format(const fs::path &block_path)
{
  const auto &extension = block_path.extension();
  if(extension == ".json")
    return Block_File_Format::json;
  if(extension == ".bin")
    return Block_File_Format::bin;
  SDPB_RUNTIME_ERROR("Unknown block file extension: ", block_path);
}

std::string block_name(const size_t block_index)
{
  return "block_data_" + std::to_string(block_index);
}

// Files of the blocks of this process,
// from an SDP in a single archive file
class Block_Data_Archive
{
public:
  Block_Data_Archive(const fs::path &sdp_path,
                     const std::vector<size_t> &block_indices)
      : reader(sdp_path)
  {
    // The archive could have 10's of thousands of entries, so we
    // make a fast lookup table.
    for(size_t index = 0; index != block_indices.size(); ++index)
      index_by_blockname.emplace(block_name(block_indices[index]), index);
  }

  struct File
  {
    size_t index; // in block_indices
    Block_File_Format format;
    std::string content;
  };
  // Each call gives the file of another block, in the order of the archive.
  // Threads can call it at the same time.
  File read_next()
  {
    const std::lock_guard<std::mutex> lock(mutex);
    while(reader.next_entry())
      {
        const fs::path path = archive_entry_pathname(reader.entry_ptr);
        const auto index_it
          = index_by_blockname.find(fs::path(path).replace_extension());
        if(index_it == index_by_blockname.end())
          continue;
        const size_t index = index_it->second;
        // The archive could have a second file for the same block
        index_by_blockname.erase(index_it);
        std::ostringstream content;
        content << &reader;
        return {index, get_block_format(path), content.str()};
      }
    SDPB_RUNTIME_ERROR("block_data file not found for one of the indices");
  }

private:
  std::mutex mutex;
  Archive_Reader reader;
  std::unordered_map<std::string, size_t> index_by_blockname;
};

fs::path get_block_path(const fs::path &sdp_path, const size_t block_index)
{
  fs::path block_path(sdp_path / (block_name(block_index) + ".bin"));
  if(!exists(block_path))
    block_path.replace_extension(".json");
  SDPB_ASSERT(exists(block_path), "Block not found: ", block_path);
  return block_path;
}

// Lets the system free the memory in which it keeps the contents of a file.
// If these fill one memory controller, the solver's matrices are not spread
// evenly over all controllers (Environment), and each iteration is slower.
void drop_from_cache([[maybe_unused]] const fs::path &path)
{
#ifdef POSIX_FADV_DONTNEED
  const int file = open(path.c_str(), O_RDONLY);
  if(file < 0)
    return;
  // Only advice: a failure changes no result
  posix_fadvise(file, 0, 0, POSIX_FADV_DONTNEED);
  close(file);
#endif
}

void resize_blocks(const size_t num_blocks, SDP &sdp)
{
  sdp.primal_objective_c.blocks.resize(num_blocks);
  sdp.free_var_matrix.blocks.resize(num_blocks);
  sdp.bilinear_bases.resize(2 * num_blocks);
  sdp.bases_blocks.resize(2 * num_blocks);
}

// index: of the block in block_info.block_indices
void set_block(SDP_Block_Data block, const size_t index, SDP &sdp)
{
  sdp.primal_objective_c.blocks[index] = std::move(block.primal_objective_c);
  sdp.free_var_matrix.blocks[index] = std::move(block.constraint_matrix);
  for(const size_t parity : {0, 1})
    {
      sdp.bilinear_bases[2 * index + parity]
        = std::move(block.bilinear_bases[parity]);
      sdp.bases_blocks[2 * index + parity]
        = std::move(block.bases_blocks[parity]);
    }
}

// Checks the sizes of a block from a source.
// Changes an empty matrix of the bilinear bases to 0 x num_points.
void check_block(const size_t block_index, const Block_Info &block_info,
                 const int64_t dual_dimension, SDP_Block &block)
{
  const auto check
    = [&](const std::string &name, const int64_t height, const int64_t width,
          const int64_t expected_height, const int64_t expected_width) {
        SDPB_ASSERT(height == expected_height && width == expected_width,
                    "SDP_Source::read_block(", block_index, "): ", name,
                    " is ", height, " x ", width, ", expected ",
                    expected_height, " x ", expected_width);
      };
  const int64_t P = block_info.get_schur_block_size(block_index);
  check("B", block.B.Height(), block.B.Width(), P, dual_dimension);
  check("c", block.c.size(), 1, P, 1);
  for(const size_t parity : {0, 1})
    {
      auto &bases = block.bilinear_bases[parity];
      const int64_t height
        = block_info.get_bilinear_bases_height(block_index, parity);
      const int64_t width
        = block_info.get_bilinear_bases_width(block_index, parity);
      if(height == 0 && bases.Height() * bases.Width() == 0)
        bases = Matrix(height, width);
      check("bilinear_bases[" + std::to_string(parity) + "]", bases.Height(),
            bases.Width(), height, width);
    }
}
}

void read_block_data(const SDP_Source &source, const Block_Info &block_info,
                     SDP &sdp, Timers &timers)
{
  Scoped_Timer timer(timers, "read_block_data");
  const size_t num_blocks = block_info.block_indices.size();
  resize_blocks(num_blocks, sdp);
  for(size_t index = 0; index != num_blocks; ++index)
    {
      const size_t block_index = block_info.block_indices.at(index);
      auto block = source.read_block(block_index);
      check_block(block_index, block_info, sdp.dual_objective_b.Height(),
                  block);
      set_block(SDP_Block_Data(std::move(block),
                               block_info.dimensions.at(block_index)),
                index, sdp);
    }
}

void read_block_data(const fs::path &sdp_path, const Block_Info &block_info,
                     SDP &sdp, Timers &timers)
{
  Scoped_Timer timer(timers, "read_block_data");

  SDPB_ASSERT(fs::exists(sdp_path), "SDP path does not exist: ", sdp_path);

  const size_t num_blocks(block_info.block_indices.size());
  resize_blocks(num_blocks, sdp);

  const auto parse_block
    = [&](std::istream &stream, const Block_File_Format format,
          const size_t index) {
        const auto block_index = block_info.block_indices.at(index);
        set_block(SDP_Block_Data(read_block(stream, format),
                                 block_info.dimensions.at(block_index)),
                  index, sdp);
      };

  if(fs::is_regular_file(sdp_path))
    {
      // Reading from the archive is sequential, parsing is parallel.
      // Each thread holds one file at a time.
      Block_Data_Archive archive(sdp_path, block_info.block_indices);
      parallel_for(num_blocks, [&](size_t) {
        const auto file = archive.read_next();
        std::istringstream stream(file.content);
        parse_block(stream, file.format, file.index);
      });
    }
  else
    {
      parallel_for(num_blocks, [&](const size_t index) {
        const auto block_path
          = get_block_path(sdp_path, block_info.block_indices.at(index));
        std::ifstream stream(block_path, std::ios::binary);
        parse_block(stream, get_block_format(block_path), index);
        drop_from_cache(block_path);
      });
    }
}
}
