#pragma once

#include "sdpb/sdpb_util/assert.hxx"

#include <filesystem>
#include <fstream>
#include <string>
#include <type_traits>

namespace Sdpb
{
// TMatrix is Matrix or a matrix with the same functions Height(), Width(),
// Get() and Set()
template <typename TMatrix>
void read_text_block(TMatrix &block, const std::filesystem::path &block_path)
{
  std::ifstream block_stream(block_path);
  if(!block_stream)
    {
      SDPB_RUNTIME_ERROR("Unable to open checkpoint file: ", block_path);
    }
  int64_t file_height, file_width;
  block_stream >> file_height >> file_width;
  if(!block_stream.good())
    {
      SDPB_RUNTIME_ERROR("Corrupted header in file: ", block_path);
    }
  SDPB_ASSERT(file_height == block.Height() && file_width == block.Width(),
              "Incompatible checkpoint file: ", block_path,
              ":  Expected dimensions (", block.Height(), ",", block.Width(),
              "), but found (", file_height, ",", file_width, ")");

  using Number = std::decay_t<decltype(block.Get(0, 0))>;
  std::string element;
  for(int64_t row = 0; row < file_height; ++row)
    for(int64_t column = 0; column < file_width; ++column)
      {
        block_stream >> element;
        block.Set(row, column, Number(element));
      }
  SDPB_ASSERT(block_stream.good(), "Corrupted data in file: ", block_path);
}

template <typename TMatrix>
void read_text_block(TMatrix &block,
                     const std::filesystem::path &block_directory,
                     const std::string &prefix, const size_t &block_index)
{
  read_text_block(block, block_directory
                           / (prefix + std::to_string(block_index) + ".txt"));
}
}
