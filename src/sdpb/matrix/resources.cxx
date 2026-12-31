#include "resources.hxx"

#include "sdpb/matrix/kernels/Memory_Pool.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"

namespace Sdpb
{
struct Thread_Limit::Control
{
  kernels::Threads threads;
};

Thread_Limit::Thread_Limit(const int num_threads)
    : control(new Control{kernels::Threads(num_threads)})
{}
Thread_Limit::~Thread_Limit() = default;

void set_matrix_memory_limit(const size_t bytes)
{
  kernels::Memory_Pool::instance().hold_at_most(bytes);
}

void release_unused_matrix_memory()
{
  kernels::Memory_Pool::instance().release_unused();
}

size_t get_available_matrix_memory()
{
  return kernels::Memory_Pool::instance().room();
}
}
