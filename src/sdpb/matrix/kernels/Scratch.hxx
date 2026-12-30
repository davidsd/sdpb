// Working memory of a kernel: a stack of bytes for each thread, kept from one
// call to the next so that kernels don't allocate. A kernel that holds a
// Scratch must not wait for other tasks: the thread could start another kernel
// meanwhile (which would be correct, but would grow the stack).
#pragma once

#include "sdpb/matrix/kernels/Array.hxx"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace Sdpb::kernels
{
class Scratch
{
  struct Stack
  {
    std::vector<Array<char>> chunks;
    size_t chunk = 0, used = 0;
  };
  static Stack &stack()
  {
    static thread_local Stack s;
    return s;
  }
  size_t chunk_at_start, used_at_start;

public:
  Scratch() : chunk_at_start(stack().chunk), used_at_start(stack().used) {}
  ~Scratch()
  {
    stack().chunk = chunk_at_start;
    stack().used = used_at_start;
  }
  Scratch(const Scratch &) = delete;
  Scratch &operator=(const Scratch &) = delete;

  // Uninitialized, aligned to 64 bytes, valid while this Scratch lives
  template <class T> T *get(const size_t count)
  {
    constexpr size_t alignment = 64, min_chunk = size_t(1) << 22;
    if(count > (std::numeric_limits<size_t>::max() - alignment) / sizeof(T))
      throw std::bad_array_new_length();
    const size_t bytes
      = (count * sizeof(T) + alignment - 1) / alignment * alignment;
    Stack &s = stack();
    while(s.chunk < s.chunks.size()
          && bytes > s.chunks[s.chunk].size() - s.used)
      {
        ++s.chunk;
        s.used = 0;
      }
    if(s.chunk == s.chunks.size())
      s.chunks.emplace_back(std::max(bytes, min_chunk), 1);
    T *result = reinterpret_cast<T *>(s.chunks[s.chunk].data() + s.used);
    s.used += bytes;
    return result;
  }
};
}
