#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"
#include "Solution_Data.hxx"
#include "sdpb/sdpa_solve/SDP.hxx"
#include "sdpb/sdp_solve/SDP_Solver/checkpoint_metadata.hxx"
#include "sdpb/sdp_solve/z_normalization.hxx"
#include "sdpb/sdp_solve/write_text_block.hxx"
#include "sdpb/sdp_solve/SDP.hxx"
#include "sdpb/sdpb_util/make_directories.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace Sdpb
{
// Invalidate both previous reports before any other setup. Collective.
inline void prepare_out_directory(const std::filesystem::path &out_directory)
{
  if(out_directory.empty())
    return;
  rethrow_on_all_processes("Preparing the output directory", [&] {
    if(mpi::Rank() != 0)
      return;
    // Both names are reserved, even when later setup fails. Do not
    // open an earlier report (it could be a link).
    if(exists(out_directory))
      {
        remove(out_directory / "out.txt");
        remove(out_directory / "out.json");
      }
  });
}

inline void write_block_vector(const Block_Vector &v,
                               const std::vector<size_t> &block_indices,
                               const std::filesystem::path &prefix)
{
  parallel_for(v.blocks.size(), [&](const size_t b) {
    const auto block_index = block_indices.at(b);
    const auto path = prefix.string() + BuildString(block_index, ".txt");
    write_text_block(v.blocks[b], path);
  });
}

inline void write_paired_block_matrix(const Paired_Block_Diagonal_Matrix &m,
                                      const std::vector<size_t> &block_indices,
                                      const std::filesystem::path &prefix)
{
  parallel_for(m.blocks.size(), [&](const size_t b) {
    if(m.blocks[b].Height() == 0)
      return;
    const auto block_index = block_indices.at(b / 2);
    const auto parity = b % 2;
    const auto path
      = prefix.string() + BuildString(2 * block_index + parity, ".txt");
    write_text_block(m.blocks[b], path);
  });
}

// The text files of x, y, X and Y (in SDPA mode x, X and Y) are a state only if
// one run has written all of them. problem.json, beside them, has the state's
// record. It says null from the first change of a file until end_text_state(),
// so that a restart refuses files of several states, or of a run that was
// stopped. A complete state without a record, as in SDPA mode, has no
// problem.json.
// Collective.
inline void begin_text_state(const std::filesystem::path &directory)
{
  rethrow_on_all_processes("Starting to write a text state", [&] {
    if(mpi::Rank() != 0)
      return;
    const auto path = directory / "problem.json";
    std::ofstream output(path);
    output << "{\"problem\": null}\n";
    output.close();
    SDPB_ASSERT(output.good(), "Error when writing to: ", path);
  });
}

// After all files. is_complete: this run has written all files of a state.
// Collective.
inline void
end_text_state(const std::filesystem::path &directory, const bool is_complete,
               const std::optional<Problem_Record> &problem)
{
  mpi::Barrier(mpi::COMM_WORLD);
  rethrow_on_all_processes("Publishing a text state", [&] {
    if(mpi::Rank() != 0)
      return;
    const auto path = directory / "problem.json";
    // Without any X nobody can take the files for a state
    if(!is_complete && exists(directory / "X_matrix_0.txt"))
      return;
    if(!is_complete || !problem.has_value())
      {
        remove(path);
        return;
      }
    const auto temporary = directory / "problem.json.tmp";
    std::ofstream output(temporary);
    output << "{\"problem\": " << to_json(problem.value()) << "}\n";
    output.close();
    SDPB_ASSERT(output.good(), "Error when writing to: ", temporary);
    rename(temporary, path);
  });
}

// A restart must not find working coordinates left from an earlier
// solution. They may be the only copy, so move them aside intact.
inline void retire_working_vector(const std::filesystem::path &file)
{
  const auto status = symlink_status(file);
  if(!exists(status))
    return;
  SDPB_ASSERT(!is_directory(status), "Expected a file at ", file);
  rename(file, unused_checkpoint_path(file));
}

// The files of write_solution. out.txt and out.json: see solve_once().
// Collective.
inline void save_solution(const Solution &solution, const SDP &sdp,
                          const SDPB_Parameters &parameters)
{
  const auto &out_directory = parameters.out_directory;
  const auto &write_solution = parameters.write_solution;
  if(out_directory.empty())
    return;
  const auto &state = solution.data().state;
  const auto &original_functional = solution.data().original_functional;

  begin_text_state(out_directory);
  rethrow_on_all_processes("Retiring old working coordinates", [&] {
    if(mpi::Rank() != 0)
      return;
    if(!sdp.working_basis.has_value() || !write_solution.vector_y)
      retire_working_vector(out_directory / "y_frame.txt");
    if(!sdp.working_basis.has_value() || !write_solution.vector_z)
      retire_working_vector(out_directory / "z_frame.txt");
  });
  if(mpi::Rank() == 0)
    {
      if(write_solution.vector_y)
        {
          write_text_block(
            state.y,
            out_directory
              / (sdp.working_basis.has_value() ? "y_frame.txt" : "y.txt"));
          if(sdp.working_basis.has_value())
            write_decimal_vector(original_functional->y,
                                 out_directory / "y.txt");
        }
      if(write_solution.vector_z)
        {
          write_z(
            state.y, sdp.normalization.value(),
            out_directory
              / (sdp.working_basis.has_value() ? "z_frame.txt" : "z.txt"));
          if(sdp.working_basis.has_value())
            write_normalized_vector(
              original_functional->y, original_functional->normalization,
              original_functional->precision, out_directory / "z.txt");
        }
    }
  const auto &block_indices = solution.data().block_info.block_indices;
  if(write_solution.vector_x)
    write_block_vector(state.x, block_indices, out_directory / "x_");
  if(write_solution.matrix_X)
    write_paired_block_matrix(state.X, block_indices,
                              out_directory / "X_matrix_");
  if(write_solution.matrix_Y)
    write_paired_block_matrix(state.Y, block_indices,
                              out_directory / "Y_matrix_");
  end_text_state(out_directory,
                 write_solution.vector_x && write_solution.vector_y
                   && write_solution.matrix_X && write_solution.matrix_Y,
                 state.problem);
}

inline void save_solution(const Sdpa::Solution &solution, const Sdpa::SDP &,
                          const SDPB_Parameters &parameters)
{
  const auto &out_directory = parameters.out_directory;
  const auto &write_solution = parameters.write_solution;
  if(out_directory.empty())
    return;
  const auto &state = solution.data().state;

  begin_text_state(out_directory);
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
  end_text_state(out_directory,
                 write_solution.vector_x && write_solution.matrix_X
                   && write_solution.matrix_Y,
                 std::nullopt);
}
}
