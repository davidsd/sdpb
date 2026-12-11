#pragma once

#include "Zero.hxx"

#include <filesystem>

namespace Sdpb
{
struct Zeros
{
  std::vector<Zero> zeros;
  El::BigFloat error;
  std::filesystem::path block_path;
};
}
