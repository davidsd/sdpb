#pragma once

#include "Block_Layout.hxx"
#include "sdpb/sdp_solve/Block_Info.hxx"
#include "sdpb/sdpa_solve/Block_Info.hxx"

#include <El.hpp>

#include <memory>
#include <vector>

namespace Sdpb
{
// The distributed parts of a Solution. The layout is the first member, so it
// is destroyed after the matrices, which point to its grid.
struct Solution_Data
{
  std::shared_ptr<const Block_Layout<Block_Info>> layout;
  // One matrix per local block
  std::vector<El::DistMatrix<El::BigFloat>> x;
  // Two matrices (parity 0, 1) per local block
  std::vector<El::DistMatrix<El::BigFloat>> X, Y;
};

namespace Sdpa
{
struct Solution_Data
{
  std::shared_ptr<const Block_Layout<Block_Info>> layout;
  // One matrix per local block
  std::vector<El::DistMatrix<El::BigFloat>> X, Y;
};
}
}
