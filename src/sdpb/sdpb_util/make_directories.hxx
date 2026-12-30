#pragma once

#include <filesystem>

namespace Sdpb
{
// As std::filesystem::create_directories(), which in GCC 10 fails if path is a
// link to a directory
inline void make_directories(const std::filesystem::path &path)
{
  if(!is_directory(path))
    create_directories(path);
}
}
