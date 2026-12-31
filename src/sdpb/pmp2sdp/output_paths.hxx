#pragma once

#include <cstdint>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

// pmp2sdp replaces its output, and clears temporary directories beside it.
// These functions decide what it may remove.

namespace Sdpb
{
// "sdp" for "sdp/" and "sdp/.": the output is removed and renamed by this
// name, which fails halfway for "sdp/.". Throws for a path that ends with
// "..".
std::filesystem::path without_trailing_separator(std::filesystem::path path);

// Whether path is the directory, or in it. Neither has to exist.
bool is_inside(const std::filesystem::path &path,
               const std::filesystem::path &directory);

// The output's name with the suffix, in the same directory as the output:
// "sdp_temp" also for "sdp/", never "sdp/_temp"
std::filesystem::path path_beside(const std::filesystem::path &output_path,
                                  const std::string &suffix);

// The output, or a temporary directory beside it. Throws if path is or contains
// the current directory, or if it is not empty and neither an SDP nor what a
// stopped run has left of one.
void check_can_be_replaced(const std::filesystem::path &path);
// The same check, and then std::filesystem::remove_all(). Makes the parent
// directory if there is none.
std::uintmax_t remove_output(const std::filesystem::path &path);

class PMP_Source;
struct Pmp2sdp_Parameters;

// Check all paths before clearing even the temporary output directories.
void check_inputs_outlive_output(
  const std::vector<std::unique_ptr<PMP_Source>> &sources,
  const Pmp2sdp_Parameters &parameters);
}
