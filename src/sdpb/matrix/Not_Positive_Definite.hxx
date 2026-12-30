#pragma once

#include <stdexcept>

namespace Sdpb
{
// A Cholesky decomposition met a pivot that isn't positive at the precision
// in use. The caller knows whether more precision can help.
struct Not_Positive_Definite : std::runtime_error
{
  using std::runtime_error::runtime_error;
};
}
