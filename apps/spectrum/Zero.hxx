#pragma once

#include <El.hpp>

namespace Sdpb
{
struct Zero
{
  El::BigFloat zero;
  El::Matrix<El::BigFloat> lambda;
  Zero(const El::BigFloat &z) : zero(z) {}
};
}
