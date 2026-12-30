// The tasks of a tiled factorization that are ready to run, most urgent first.
#pragma once

#include "sdpb/matrix/kernels/q/Tile_Layout.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <atomic>
#include <cstdint>
#include <mutex>
#include <optional>
#include <queue>
#include <vector>

namespace Sdpb::kernels
{
enum class Tile_Work
{
  factor,      // Cholesky factor of diagonal tile (i, i)
  convert,     // residues of the received factor tile (i, j)
  solve,       // some columns of the factor's tile (i, j), i < j
  update,      // subtract the products of finished panels from tile (i, j)
  update_group // the same for all tiles of group (i, j)
};
struct Tile_Task
{
  Tile_Work work;
  int i, j;
  int part; // of a solve: which columns

  // What the panel of row i needs comes first, and in it what the next panel
  // waits for. So panels follow one another closely while updates far from
  // them wait.
  [[nodiscard]] int64_t urgency() const
  {
    const int64_t distance = j - i;
    switch(work)
      {
      case Tile_Work::factor: return key(i, 0, 0);
      case Tile_Work::convert: return key(i, 1, distance);
      case Tile_Work::solve: return key(i, 2, distance);
      case Tile_Work::update: return key(i, 3, distance);
      case Tile_Work::update_group:
        return key(Tile_Layout::group_begin(i), 4, distance);
      }
    SDPB_LOGIC_ERROR("Unknown Tile_Work: ", int(work));
  }

private:
  static int64_t
  key(const int64_t row, const int64_t stage, const int64_t distance)
  {
    return (row << 35) + (stage << 32) + distance;
  }
};

class Tile_Queue
{
  struct Entry
  {
    int64_t urgency;
    Tile_Task task;
    bool operator<(const Entry &other) const
    {
      return urgency > other.urgency;
    }
  };
  // The mutex protects entries. The atomic count lets idle workers
  // check for work without contending for the mutex.
  std::mutex mutex;
  std::priority_queue<Entry> entries;
  std::atomic<size_t> count{0};

public:
  void push(const Tile_Task &task)
  {
    const std::lock_guard<std::mutex> lock(mutex);
    entries.push({task.urgency(), task});
    ++count;
  }
  // The most urgent task, if there is one
  std::optional<Tile_Task> pop()
  {
    if(count == 0)
      return std::nullopt;
    const std::lock_guard<std::mutex> lock(mutex);
    if(entries.empty())
      return std::nullopt;
    const Tile_Task task = entries.top().task;
    entries.pop();
    --count;
    return task;
  }
};
}
