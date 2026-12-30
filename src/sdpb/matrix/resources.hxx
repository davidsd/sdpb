#pragma once

#include <cstddef>
#include <memory>

namespace Sdpb
{
// At most this many threads compute while the object exists
class Thread_Limit
{
public:
  explicit Thread_Limit(int num_threads);
  ~Thread_Limit();

private:
  struct Control;
  std::unique_ptr<Control> control;
};

// Memory of matrices is kept for later matrices, see kernels/Memory_Pool.hxx.
// Above this number of bytes in the process, free memory is returned to the
// system. Memory in use may exceed the limit.
void set_matrix_memory_limit(size_t bytes);
// Give back the pages kept for reuse, without changing the limit.
void release_unused_matrix_memory();
// What is left below the limit, zero if more is in use
size_t get_available_matrix_memory();
}
