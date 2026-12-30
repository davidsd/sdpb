#pragma once

#include "sdpb/sdpb_util/Verbosity.hxx"

#include <filesystem>

namespace Sdpb
{
// iterations.json is a JSON array. print_iteration() adds one element for each
// iteration. Both functions are collective and do nothing for an empty path.

// Moves an old out/iterations.json e.g. to out/iterations.0.json, and an old
// out/c_minus_By/ to out/c_minus_By.0/. Then opens the array.
void open_iterations_json(const std::filesystem::path &iterations_json_path,
                          const Verbosity &verbosity);
void close_iterations_json(const std::filesystem::path &iterations_json_path);
}
