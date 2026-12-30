#pragma once

#include <cstddef>
#include <functional>

namespace Sdpb
{
// Run body(i) for 0 <= i < count on available threads. Calls can nest.
// The body must not call MPI.
// On failure cancel outstanding work, join and rethrow at the caller.
void parallel_for(size_t count, const std::function<void(size_t)> &body);
}
