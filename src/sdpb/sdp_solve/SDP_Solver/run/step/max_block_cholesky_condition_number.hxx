#pragma once

#include "sdpb/matrix/Matrix.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <limits>
#include <utility>
#include <vector>

namespace Sdpb
{
// Max condition number among all blocks of all processes, and the index that
// get_block_index(local_index) gives for this block (the smallest index, if
// several blocks have the same number).
// Collective.
template <class Cholesky, class Get_Block_Index>
std::pair<int, BigFloat>
max_block_cholesky_condition_number(const std::vector<Cholesky> &blocks,
                                    const Get_Block_Index &get_block_index)
{
  constexpr int no_block = std::numeric_limits<int>::max();
  int max_block_index = no_block;
  BigFloat max_cond_number = -1;
  for(size_t i = 0; i < blocks.size(); ++i)
    {
      // Constant constraints have empty odd parity blocks
      if(blocks[i].get_L().Height() == 0)
        continue;
      const BigFloat cond_number
        = cholesky_condition_number(blocks[i].get_L());
      const int block_index = get_block_index(i);
      if(cond_number > max_cond_number
         || (cond_number == max_cond_number && block_index < max_block_index))
        {
          max_cond_number = cond_number;
          max_block_index = block_index;
        }
    }

  const BigFloat global_max
    = mpi::AllReduce(max_cond_number, mpi::MAX, mpi::COMM_WORLD);
  if(max_cond_number != global_max)
    max_block_index = no_block;
  return {mpi::AllReduce(max_block_index, mpi::MIN, mpi::COMM_WORLD),
          global_max};
}
}
