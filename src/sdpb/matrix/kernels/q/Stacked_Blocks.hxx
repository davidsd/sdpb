// Small blocks of P with the same columns, put below one another.
//
// The sum of P_j^T P_j over some blocks is P^T P for the blocks' rows in one
// matrix. A conversion to residues and a product have costs that don't depend
// on the number of rows, so for problems with thousands of blocks of a few
// rows they are done for many blocks at once. Q is exact in residues, so
// nothing else changes.
#pragma once

#include "sdpb/matrix/kernels/q/P_Block.hxx"

#include "sdpb/matrix/kernels/Threads.hxx"

#include <algorithm>
#include <map>
#include <vector>

namespace Sdpb::kernels
{
template <int L> class Stacked_Blocks
{
  // Taller blocks stay by themselves: they gain nothing, and their zeros are
  // worth leaving out
  static constexpr size_t max_block_rows = 32, max_stack_rows = 256;

  std::vector<Array<kernels::Fixed_Float<L>>> stacks;

public:
  std::vector<P_Block<L>> blocks;

  explicit Stacked_Blocks(const std::vector<P_Block<L>> &originals)
  {
    std::vector<std::vector<size_t>> members;
    std::vector<size_t> rows;
    // The stack that can still grow, by its columns
    std::map<std::vector<int>, size_t> open;
    for(size_t b = 0; b < originals.size(); ++b)
      {
        const size_t height = originals[b].height;
        if(height > max_block_rows)
          {
            blocks.push_back(originals[b]);
            continue;
          }
        const auto [found, is_new]
          = open.try_emplace(originals[b].columns, members.size());
        if(is_new || rows[found->second] + height > max_stack_rows)
          {
            found->second = members.size();
            members.emplace_back();
            rows.push_back(0);
          }
        members[found->second].push_back(b);
        rows[found->second] += height;
      }
    stacks.resize(members.size());
    const size_t num_tall = blocks.size();
    blocks.resize(num_tall + members.size());
    parallel_for(members.size(), [&](const size_t s) {
      const auto &first = originals[members[s].front()];
      auto &stack = blocks[num_tall + s];
      if(members[s].size() == 1)
        {
          stack = first;
          return;
        }
      const size_t width = first.columns.size();
      stack.height = rows[s];
      stack.columns = first.columns;
      stack.first_row.assign(width, int(rows[s]));
      size_t row = 0;
      for(const size_t b : members[s])
        {
          const auto &block = originals[b];
          for(size_t c = 0; c < width; ++c)
            if(size_t(block.first_row[c]) < block.height)
              stack.first_row[c]
                = std::min(stack.first_row[c], int(row) + block.first_row[c]);
          row += block.height;
        }
      stacks[s] = stack.make_entries();
      for(size_t c = 0; c < width; ++c)
        {
          kernels::Fixed_Float<L> *to = stacks[s].data() + stack.start[c];
          size_t row = 0;
          for(const size_t b : members[s])
            {
              const auto &block = originals[b];
              for(int r = std::max(0, stack.first_row[c] - int(row));
                  r < int(block.height); ++r)
                to[row + r] = r < block.first_row[c]
                                ? kernels::Fixed_Float<L>()
                                : block.column(c)[r];
              row += block.height;
            }
        }
    });
  }
};
}
