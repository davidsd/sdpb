#pragma once

#include "sdpb/solve/SDPB_Parameters.hxx"

#include <filesystem>
#include <iosfwd>

namespace Sdpb
{
struct SDPB_App_Parameters
{
  std::filesystem::path sdp_path;
  // Everything but the SDP
  SDPB_Parameters parameters;

  SDPB_App_Parameters(int argc, char **argv, const Environment &env);
  // False after --help and --version
  [[nodiscard]] bool is_valid() const;
  // .dat, .dat-s, .dat.gz or .dat-s.gz
  [[nodiscard]] bool is_sdpa() const;
};

std::ostream &operator<<(std::ostream &os, const SDPB_App_Parameters &p);
}
