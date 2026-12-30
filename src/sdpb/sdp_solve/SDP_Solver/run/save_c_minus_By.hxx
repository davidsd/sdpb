#pragma once

#include "sdpb/sdp_solve/Block_Matrix/Block_Vector.hxx"
#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdp_solve/SDP_Solver/checkpoint_matrix.hxx"
#include "sdpb/sdp_solve/SDP_Solver/checkpoint_header.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/json/Json_Writer.hxx"
#include "sdpb/sdpb_util/make_directories.hxx"

#include <fstream>

namespace Sdpb
{
// All blocks of v, on every process.
// Collective.
inline std::vector<Matrix>
gather_blocks(const Block_Vector &v, const Block_Info &block_info)
{
  const size_t num_blocks = block_info.dimensions.size();
  std::vector<int> local_owner(num_blocks, -1);
  std::vector<Matrix> blocks;
  for(size_t block_index = 0; block_index < num_blocks; ++block_index)
    blocks.emplace_back(block_info.get_schur_block_size(block_index), 1);
  for(size_t index = 0; index < block_info.block_indices.size(); ++index)
    {
      const auto block_index = block_info.block_indices.at(index);
      local_owner.at(block_index) = mpi::Rank();
      blocks.at(block_index) = v.blocks.at(index);
    }
  for(size_t block_index = 0; block_index < num_blocks; ++block_index)
    {
      const int owner = mpi::AllReduce(local_owner.at(block_index), mpi::MAX,
                                       mpi::COMM_WORLD);
      auto &block = blocks.at(block_index);
      std::vector<uint8_t> elements(checkpoint_elements_size(block));
      if(mpi::Rank() == owner)
        write_checkpoint_elements(block, elements.data());
      mpi::Broadcast(elements.data(), elements.size(), owner, mpi::COMM_WORLD);
      if(mpi::Rank() != owner)
        set_checkpoint_elements(elements, block, checkpoint_precision());
    }
  return blocks;
}

// Save vector c - B.y
// TODO split calculation and writing
// TODO reuse calculation in compute_dual_residues_and_error()
// Collective.
inline void
save_c_minus_By(const std::filesystem::path &path,
                const Block_Info &block_info, const SDP &sdp, const Matrix &y,
                const Verbosity &verbosity, Timers &timers)
{
  Scoped_Timer timer(timers, "save_c_minus_By");

  // Blocks of this process
  Block_Vector local_c_minus_By = sdp.primal_objective_c;
  parallel_for(local_c_minus_By.blocks.size(), [&](const size_t index) {
    Gemv(Orientation::NORMAL, BigFloat(-1), sdp.free_var_matrix.blocks[index],
         y, BigFloat(1), local_c_minus_By.blocks[index]);
  });

  const int rank = mpi::Rank();
  const auto c_minus_By = gather_blocks(local_c_minus_By, block_info);

  // Write block vector to file.
  // Example:
  // If there are two blocks, each having three element,
  // then the JSON output will look like:
  // {"c_minus_By" : [["111","222","333], ["44","55","66"]]}
  {
    if(rank != 0)
      return;

    if(verbosity >= Verbosity::debug)
      {
        Output("Saving (c-B.y) to: ", path);
      }

    if(path.has_parent_path())
      make_directories(path.parent_path());

    std::ofstream os(path);
    if(!os.good())
      {
        SDPB_PRINT_WARNING("Cannot write (c-B.y) to ", path);
        return;
      }
    rapidjson::OStreamWrapper osw(os);
    Json_Writer writer(osw);
    writer.StartObject();
    writer.Key("c_minus_By");
    writer.StartArray();
    for(const auto &block : c_minus_By)
      {
        SDPB_ASSERT_EQUAL(block.Width(), 1);
        writer.StartArray();
        for(int i = 0; i < block.Height(); ++i)
          {
            writer.BigFloat(block.Get(i, 0));
          }
        writer.EndArray();
      }
    writer.EndArray();
    writer.EndObject();
    SDPB_ASSERT(writer.IsComplete());
    os.close();
    if(!os.good())
      SDPB_PRINT_WARNING("Error when writing (c-B.y) to ", path);
  }
}
}
