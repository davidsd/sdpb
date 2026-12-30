#pragma once

#include "sdpb/sdp_solve/Block_Info.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <filesystem>

namespace Sdpb
{
// Rank zero. A consumed iterate has no matrix for an empty odd block.
inline void
retire_text_state(const std::filesystem::path &path, const Block_Info &blocks)
{
  const auto erase = [&](const std::filesystem::path &file) {
    if(is_regular_file(symlink_status(file)))
      remove(file);
  };
  for(size_t b = 0; b < blocks.num_points.size(); ++b)
    {
      erase(path / BuildString("x_", b, ".txt"));
      for(size_t parity = 0; parity < 2; ++parity)
        if(blocks.get_psd_matrix_block_size(b, parity) != 0)
          {
            const auto i = 2 * b + parity;
            erase(path / BuildString("X_matrix_", i, ".txt"));
            erase(path / BuildString("Y_matrix_", i, ".txt"));
          }
    }
  erase(path / "problem.json");
  erase(path / "y.txt");
  if(is_empty(path))
    remove(path);
  else
    SDPB_PRINT_WARNING("Leaving unrecognized files in ", path);
}
}
