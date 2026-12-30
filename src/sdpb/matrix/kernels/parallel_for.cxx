#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"

namespace Sdpb
{
void parallel_for(const size_t count, const std::function<void(size_t)> &body)
{
  // oneTBB joins the tasks before propagating the first exception.
  kernels::parallel_for(count, body);
}
}
