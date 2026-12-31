// Q, of order N, is cut into square tiles of tile_size rows and columns. Only
// the tiles (i, j) with i <= j are kept. Square groups of group_tiles x
// group_tiles neighboring tiles belong together: they are dealt out to the
// processes in a two-dimensional cyclic pattern.
#pragma once

#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace Sdpb::kernels
{
struct Tile_Layout
{
  // Products for a whole group read a factor's tile from memory once for
  // several tiles. With all threads at work the memory, not the arithmetic,
  // holds up products of single tiles
  static constexpr int group_tiles = 3;

  const int order, tile_size, num_tiles, num_groups;
  const int rank, num_ranks;
  int grid_height, grid_width;

  static int tiles_for_order(const int order, const int tile_size)
  {
    SDPB_ASSERT(order > 0 && tile_size > 0, SDPB_DEBUG_STRING(order),
                SDPB_DEBUG_STRING(tile_size));
    return 1 + (order - 1) / tile_size;
  }

  Tile_Layout(const int order, const int tile_size, const int rank,
              const int num_ranks)
      : order(order),
        tile_size(tile_size),
        num_tiles(tiles_for_order(order, tile_size)),
        num_groups(1 + (num_tiles - 1) / group_tiles),
        rank(rank),
        num_ranks(num_ranks),
        grid_height(1),
        grid_width(num_ranks)
  {
    // The grid closest to a square has the fewest receivers of a tile
    for(int height = 1; height <= num_ranks / height; ++height)
      if(num_ranks % height == 0)
        {
          grid_height = height;
          grid_width = num_ranks / height;
        }
  }

  [[nodiscard]] int begin(const int tile) const
  {
    return tile >= num_tiles ? order : tile * tile_size;
  }
  [[nodiscard]] int size(const int tile) const
  {
    return std::min(tile_size, order - begin(tile));
  }
  [[nodiscard]] int owner(const int i, const int j) const
  {
    return group(i) % grid_height + grid_height * (group(j) % grid_width);
  }
  static int group(const int tile) { return tile / group_tiles; }
  static int group_begin(const int group) { return group * group_tiles; }
  [[nodiscard]] int group_end(const int group) const
  {
    return std::min(num_tiles, group_begin(group + 1));
  }
  [[nodiscard]] bool is_local(const int i, const int j) const
  {
    return owner(i, j) == rank;
  }
  // Position of tile (i, j), i <= j, in the order (0,0), (0,1), (1,1), (0,2),
  // ... Also used for groups
  static size_t index(const int i, const int j)
  {
    return size_t(j) * (size_t(j) + 1) / 2 + i;
  }
  [[nodiscard]] size_t num_upper_tiles() const { return index(0, num_tiles); }

  // The other processes that hold a tile (k, j), j > k. They need the factor's
  // diagonal tile (k, k).
  [[nodiscard]] std::vector<int> receivers_of_diagonal(const int k) const
  {
    std::vector<bool> needs(num_ranks, false);
    for(int j = k + 1; j < num_tiles; ++j)
      needs[owner(k, j)] = true;
    return others(needs);
  }
  // The other processes that hold a tile (a, j) or (i, a) with k < i <= a <= j.
  // They need the factor's tile (k, a), a > k, for the update by panel k.
  [[nodiscard]] std::vector<int>
  receivers_of_panel_tile(const int k, const int a) const
  {
    std::vector<bool> needs(num_ranks, false);
    for(int j = a; j < num_tiles; ++j)
      needs[owner(a, j)] = true;
    for(int i = k + 1; i < a; ++i)
      needs[owner(i, a)] = true;
    return others(needs);
  }

private:
  [[nodiscard]] std::vector<int> others(const std::vector<bool> &needs) const
  {
    std::vector<int> result;
    for(int r = 0; r < num_ranks; ++r)
      if(needs[r] && r != rank)
        result.push_back(r);
    return result;
  }
};
}
