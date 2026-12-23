#pragma once

#include "sdpb/pmp2sdp/Pmp2sdp_Parameters.hxx"

#include <filesystem>

namespace Sdpb
{
struct Pmp2sdp_App_Parameters
{
  std::filesystem::path input_file;
  // Everything but the input
  Pmp2sdp_Parameters parameters;

  Pmp2sdp_App_Parameters(int argc, char **argv);
  [[nodiscard]] bool is_valid() const;
};
}
