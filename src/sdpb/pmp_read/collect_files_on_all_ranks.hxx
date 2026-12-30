#pragma once

#include <filesystem>
#include <functional>
#include <vector>

namespace Sdpb
{
// The same as collect_files_expanding_nsv(), with the ranks sharing the work.
// Making a path canonical looks up each of its directories, which takes
// milliseconds on a network file system, and an .nsv file may list hundreds
// of files.
// Rank 0 calls on_list for every list file before reading it.
// Collective over all ranks; the input files are those of rank 0.
std::vector<std::filesystem::path> collect_files_on_all_ranks(
  const std::vector<std::filesystem::path> &input_files,
  const std::function<void(const std::filesystem::path &)> &on_list = {});
}
