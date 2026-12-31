#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "make_solution.hxx"
#include "sdpb/sdp_solve/write_text_block.hxx"
#include "sdpb/sdp_solve/z_normalization.hxx"

#include "sdpb/matrix/parallel_for.hxx"

#include <filesystem>
#include <fstream>
#include <string>

namespace Sdpb
{
// solve() calls it first: fails now, not at the end, if out_directory can't be
// written, and removes out.json of an earlier run, which would look like the
// result of this one if this one fails.
inline void prepare_out_directory(const std::filesystem::path &out_directory)
{
  if(out_directory.empty() || mpi::Rank() != 0)
    return;
  std::filesystem::create_directories(out_directory);
  std::filesystem::remove(out_directory / "out.json");
  const std::ofstream ofs(out_directory / "out.txt");
  SDPB_ASSERT(ofs.good(), "Cannot write to outDir: ", out_directory);
}

// The files of write_solution. out.txt and out.json: see solve_once().
inline void save_solution(const Solution &solution, const SDP &sdp,
                          const SDPB_Parameters &parameters)
{
  const auto &out_directory = parameters.out_directory;
  const auto &write_solution = parameters.write_solution;
  if(out_directory.empty())
    return;

  if(mpi::Rank() == 0)
    {
      if(write_solution.vector_y)
        write_text_block(to_column(solution.y), out_directory / "y.txt");
      if(write_solution.vector_z)
        {
          SDPB_ASSERT(sdp.normalization.has_value());
          write_z(to_column(solution.y), sdp.normalization.value(),
                  out_directory / "z.txt");
        }
    }

  // <prefix><number>.txt
  const auto write_block = [&](const Matrix &block, const std::string &prefix,
                               const size_t number) {
    write_text_block(block, out_directory
                              / (prefix + std::to_string(number) + ".txt"));
  };
  const auto &block_indices = solution.block_indices();
  if(write_solution.vector_x)
    {
      for(size_t b = 0; b < block_indices.size(); ++b)
        write_block(solution.x(b), "x_", block_indices[b]);
    }
  // Constant constraints have empty blocks of odd parity: no files
  if(write_solution.matrix_X)
    {
      for(size_t b = 0; b < block_indices.size(); ++b)
        for(const size_t parity : {0, 1})
          if(solution.X(b, parity).Height() != 0)
            write_block(solution.X(b, parity), "X_matrix_",
                        2 * block_indices[b] + parity);
    }
  if(write_solution.matrix_Y)
    {
      for(size_t b = 0; b < block_indices.size(); ++b)
        for(const size_t parity : {0, 1})
          if(solution.Y(b, parity).Height() != 0)
            write_block(solution.Y(b, parity), "Y_matrix_",
                        2 * block_indices[b] + parity);
    }
}

inline void save_solution(const Sdpa::Solution &solution, const Sdpa::SDP &,
                          const SDPB_Parameters &parameters)
{
  const auto &out_directory = parameters.out_directory;
  const auto &write_solution = parameters.write_solution;
  if(out_directory.empty())
    return;
  const auto &state = solution.data().state;

  if(write_solution.vector_x && mpi::Rank() == 0)
    write_text_block(state.x, out_directory / "x.txt");
  const auto write_blocks
    = [&](const Block_Diagonal_Matrix &m, const std::string &prefix) {
        parallel_for(m.blocks.size(), [&](const size_t b) {
          const auto block_index = solution.block_indices().at(b);
          write_text_block(
            m.blocks[b],
            out_directory / (prefix + std::to_string(block_index) + ".txt"));
        });
      };
  if(write_solution.matrix_X)
    write_blocks(state.X, "X_matrix_");
  if(write_solution.matrix_Y)
    write_blocks(state.Y, "Y_matrix_");
}
}
