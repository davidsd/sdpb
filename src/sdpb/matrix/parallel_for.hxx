#pragma once

#include <cstddef>
#include <functional>
#include <vector>

namespace Sdpb
{
// Run body(i) for 0 <= i < count on available threads. Calls can nest.
// The body must not call MPI.
// On failure cancel outstanding work, join and rethrow at the caller.
void parallel_for(size_t count, const std::function<void(size_t)> &body);

// As parallel_for() with count = costs.size(), but the costs of the calls that
// run at the same time add up to at most budget, for example in memory. The
// calls begin with the largest cost. One that costs more than budget runs
// alone. Free threads help with the parallel loops inside body.
void parallel_for_within_budget(const std::vector<size_t> &costs,
                                size_t budget,
                                const std::function<void(size_t)> &body);
}
