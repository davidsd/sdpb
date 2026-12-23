#pragma once

#include <El.hpp>

namespace Sdpb
{
// How a problem's blocks are distributed: the blocks of this rank, and the
// grid of the ranks that share them. El::DistMatrix keeps a pointer to its
// grid, so the solver and the Solutions made with a layout share it through a
// std::shared_ptr.
template <class TBlock_Info> struct Block_Layout
{
  const TBlock_Info block_info;
  const El::Grid grid;

  // Block_Info can't be moved: create_block_info() returns it
  template <class TFunction>
  explicit Block_Layout(const TFunction &create_block_info)
      : block_info(create_block_info()), grid(block_info.mpi_comm.value)
  {}
  Block_Layout(const Block_Layout &) = delete;
  Block_Layout &operator=(const Block_Layout &) = delete;
};
}
