// Memory for matrices, kept for the next matrix of about the same size.
//
// An iteration makes and drops the same matrices as the one before. malloc
// returns large pieces to the system, and their next use takes a page fault for
// every 4 kB. All threads share one address space, and their page faults wait
// for each other in the kernel, which is slow with many threads.
//
// But a stage needs other sizes than the one before, and the large blocks come
// before the small ones. So half as much again as the data may lie in free
// pieces that nobody can use. Above a limit, pages of free pieces are given
// back before a piece takes new ones. The program then holds hardly more than
// it uses at the same time. Below the limit we keep them, since giving them
// back takes time and the next use takes page faults again.
//
// The pieces lie in a few large areas. MPI sends and receives matrices, and
// for that a network library may pin their pages and mark them as not for
// forked children, one piece at a time. Marked pieces between others that
// aren't, such as malloc's headers, each cut a mapping of the system in two,
// and Linux allows a process 65530 mappings. So whole areas are marked from
// the start. A library may take the mark away when it unpins a piece, so the
// areas are marked again after messages.
#pragma once

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <memory>
#include <limits>
#include <mutex>
#include <new>
#include <vector>

#include <sys/mman.h>

namespace Sdpb::kernels
{
class Memory_Pool
{
  struct Size_Class
  {
    // Both lists are shared by all threads and protected by this lock.
    std::mutex mutex;
    std::vector<void *> free;
    // Free, and their pages are given back: the next use takes page faults
    std::vector<void *> without_pages;
  };
  static constexpr size_t large_page = size_t(1) << 21;
  // Sizes 2^k (4 + i) / 4, i = 0 .. 3, at most a quarter more than asked for.
  // From 2 MB on they are rounded up to whole large pages, which can add more
  // (2.5 MB take 4), and less the larger the piece
  static constexpr int log2_smallest = 12, num_powers = 36;
  std::array<Size_Class, 4 * num_powers> classes;

  static size_t size_of(const int index)
  {
    return (size_t(4 + index % 4) << (log2_smallest + index / 4)) / 4;
  }
  static size_t alignment_of(const int index)
  {
    return size_of(index) >= large_page ? large_page : 4096;
  }
  static size_t allocated_size_of(const int index)
  {
    const size_t alignment = alignment_of(index);
    return (size_of(index) + alignment - 1) / alignment * alignment;
  }

  // New pieces are cut from the current area of their kind: whole large pages,
  // or smaller pieces. Those lie in pages of 4 kB, which are dealt out to all
  // memory controllers: a small matrix in a large page would lie on one.
  // What is left when the next piece doesn't fit is never touched and takes no
  // memory
  static constexpr size_t area_size = size_t(1) << 28;
  std::mutex area_mutex;
  struct Rest
  {
    char *begin = nullptr, *end = nullptr;
  };
  Rest rest_for_small_pieces, rest_for_large_pieces;
  struct Area
  {
    void *memory;
    size_t bytes;
  };
  std::vector<Area> areas;

  static void exclude_from_fork([[maybe_unused]] const Area &area)
  {
#ifdef __linux__
    // Without this there may be too many mappings in a long run, but
    // nothing else changes. The program starts no children that use matrices
    if(madvise(area.memory, area.bytes, MADV_DONTFORK) != 0)
      std::perror("madvise, marking memory as not for children");
#endif
  }
  // At a multiple of large_page. bytes: whole large pages. The area_mutex is
  // held.
  char *new_area(const size_t bytes)
  {
    areas.push_back({MAP_FAILED, bytes + large_page});
    auto &area = areas.back();
    area.memory = mmap(nullptr, area.bytes, PROT_READ | PROT_WRITE,
                       MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    if(area.memory == MAP_FAILED)
      {
        areas.pop_back();
        throw std::bad_alloc();
      }
    exclude_from_fork(area);
    const size_t past = reinterpret_cast<uintptr_t>(area.memory) % large_page;
    return static_cast<char *>(area.memory) + (past ? large_page - past : 0);
  }
  char *new_piece(const size_t size)
  {
    const std::lock_guard<std::mutex> lock(area_mutex);
    // It would leave too much of an area unused
    if(size > area_size / 8)
      return new_area((size + large_page - 1) / large_page * large_page);
    const bool is_large = size >= large_page;
    auto &[begin, end]
      = is_large ? rest_for_large_pieces : rest_for_small_pieces;
    if(size > size_t(end - begin))
      {
        begin = new_area(area_size);
        end = begin + area_size;
#ifdef __linux__
        if(!is_large && madvise(begin, area_size, MADV_NOHUGEPAGE) != 0)
          std::perror("madvise, asking for small pages");
#endif
      }
    begin += size;
    return begin - size;
  }

  // Bytes of the pieces in use; of all that have their pages, in use or free;
  // and how many there may be before pages are given back
  std::atomic<size_t> in_use = 0, resident = 0,
                      limit = std::numeric_limits<size_t>::max();

  // All threads and processes on this node update the same counter during
  // a solve. Each process remembers only peaks reached by its own threads.
  // The pointer changes only between solves, with all workers idle.
  std::atomic<size_t> *node_in_use = nullptr;
  std::atomic<size_t> peak = 0;

  std::atomic<bool> warned = false;

  static bool release_pages(void *memory, const size_t bytes) noexcept
  {
#ifdef __linux__
    constexpr int advice = MADV_DONTNEED;
#else
    // The system takes them when it needs them
    constexpr int advice = MADV_FREE;
#endif
    if(madvise(memory, bytes, advice) == 0)
      return true;
    std::perror("madvise, giving back the pages of a matrix");
    return false;
  }
  // Start with the largest free pieces. Release a whole size class
  // before looking for another, including pieces on ordinary pages.
  // Otherwise many small idle matrices can fill the node by themselves.
  void release_free_pages(const size_t target)
  {
    for(int index = classes.size() - 1; index >= 0; --index)
      {
        auto &[mutex, free, without_pages] = classes[index];
        const std::lock_guard<std::mutex> lock(mutex);
        if(resident <= target)
          return;
        const size_t size = allocated_size_of(index);
        while(!free.empty())
          {
            void *const memory = free.back();
            if(!release_pages(memory, size))
              return;
            free.pop_back();
            keep(without_pages, memory);
            resident -= size;
          }
      }
  }

  // Returning a matrix from a destructor must also work under memory pressure.
  static bool keep(std::vector<void *> &list, void *piece) noexcept
  {
    try
      {
        list.push_back(piece);
        return true;
      }
    catch(const std::exception &e)
      {
        std::fprintf(stderr, "Cannot keep a matrix's memory for later (%s)\n",
                     e.what());
        return false;
      }
  }

public:
  // Between stages there may be no further use for any of the free pieces.
  void release_unused() { release_free_pages(0); }

  // What is in use is never refused, whatever the limit
  void hold_at_most(const size_t bytes)
  {
    limit = bytes;
    warned = false;
    if(resident > limit)
      release_free_pages(limit);
  }
  // What can still be used without going above the limit
  [[nodiscard]] size_t room() const
  {
    const size_t used = in_use, most = limit;
    return most > used ? most - used : 0;
  }

  // The class of smaller pieces, which are malloc's. For Array, which keeps the
  // class of its piece
  static constexpr int no_class = -1;
  static int class_of(const size_t bytes)
  {
    if(bytes < (size_t(1) << log2_smallest) / 2)
      return no_class;
    if(bytes > size_of(4 * num_powers - 1))
      throw std::bad_array_new_length();
    int index = 0;
    const int log2 = 63 - __builtin_clzll(bytes);
    if(log2 > log2_smallest)
      index = 4 * (log2 - log2_smallest);
    while(size_of(index) < bytes)
      ++index;
    return index;
  }

  [[nodiscard]] size_t bytes_in_use() const { return in_use; }

  // Start with all live allocations, including any from an earlier solve.
  // The caller initializes the shared counter before any process allocates.
  void start_tracking(std::atomic<size_t> &counter, const size_t initial_bytes)
  {
    node_in_use = &counter;
    peak = initial_bytes;
  }
  void stop_tracking() { node_in_use = nullptr; }
  [[nodiscard]] size_t peak_bytes() const { return peak; }

  // Aligned to 64 bytes
  void *get(const size_t bytes, const int size_class)
  {
    if(size_class == no_class)
      {
        void *result = std::aligned_alloc(64, (bytes + 63) / 64 * 64);
        if(!result)
          throw std::bad_alloc();
        return result;
      }
    const size_t size = allocated_size_of(size_class);
    void *const memory = get_piece(size_class, size);
    if(node_in_use)
      {
        const size_t total
          = node_in_use->fetch_add(size, std::memory_order_relaxed) + size;
        size_t previous = peak.load(std::memory_order_relaxed);
        while(total > previous
              && !peak.compare_exchange_weak(previous, total,
                                             std::memory_order_relaxed))
          {}
      }
    return memory;
  }

private:
  void *get_piece(const int size_class, const size_t size)
  {
    auto &[mutex, free, without_pages] = classes.at(size_class);
    const size_t used = in_use += size;
    if(used > limit && !warned.exchange(true))
      std::fprintf(stderr,
                   "Warning: active matrix allocations in this process "
                   "(%zu bytes including rounding) exceed its share of "
                   "--maxMemory (%zu bytes). The solve will continue. "
                   "Use more nodes if it runs out of memory.\n",
                   used, limit.load());
    void *result = nullptr;
    {
      const std::lock_guard<std::mutex> lock(mutex);
      if(!free.empty())
        {
          result = free.back();
          free.pop_back();
          return result;
        }
      if(!without_pages.empty())
        {
          result = without_pages.back();
          without_pages.pop_back();
        }
    }
    resident += size;
    if(resident > limit && resident > in_use)
      release_free_pages(limit);
    if(result)
      return result;
    try
      {
        return new_piece(size);
      }
    catch(...)
      {
        in_use -= size;
        resident -= size;
        throw;
      }
  }

public:
  void give_back(void *memory, const int size_class)
  {
    if(size_class == no_class)
      {
        std::free(memory);
        return;
      }
    const size_t size = allocated_size_of(size_class);
    if(node_in_use)
      node_in_use->fetch_sub(size, std::memory_order_relaxed);
    in_use -= size;
    auto &[mutex, free, without_pages] = classes[size_class];
    const std::lock_guard<std::mutex> lock(mutex);
    if(!keep(free, memory)
       && release_pages(memory, allocated_size_of(size_class)))
      resident -= allocated_size_of(size_class);
  }

  // After messages, when a network library may have changed the marks of
  // single pieces: the system joins the mappings again
  void exclude_areas_from_fork()
  {
    const std::lock_guard<std::mutex> lock(area_mutex);
    for(const auto &area : areas)
      exclude_from_fork(area);
  }

  // Lives until the end of the program: threads may end after static objects do
  static Memory_Pool &instance()
  {
    static Memory_Pool *const pool = std::make_unique<Memory_Pool>().release();
    return *pool;
  }
};
}
