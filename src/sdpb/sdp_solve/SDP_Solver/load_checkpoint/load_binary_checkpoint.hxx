#pragma once

#include "sdpb/sdp_solve/SDP_Solver/checkpoint_header.hxx"
#include "sdpb/sdp_solve/SDP_Solver/checkpoint_matrix.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <filesystem>
#include <fstream>
#include <boost/property_tree/json_parser.hpp>

namespace Sdpb
{
// Load binary checkpoint. If reading fails on one process, all throw.
// Collective.

template <class TSolver>
bool load_binary_checkpoint(const std::filesystem::path &checkpoint_directory,
                            const Verbosity &verbosity, TSolver &solver)
{
  namespace fs = std::filesystem;
  int64_t current_generation(-1), backup_generation(-1);
  // Rounded up to whole limbs, as BigFloat is written
  const auto current_precision = static_cast<int64_t>(mpf_get_default_prec());
  int64_t checkpoint_precision = current_precision;
  rethrow_on_all_processes("Reading checkpoint metadata", [&] {
    if(mpi::Rank() != 0)
      return;
    fs::path metadata(checkpoint_directory / "checkpoint.json");
    if(exists(metadata))
      {
        boost::property_tree::ptree tree;
        boost::property_tree::read_json(metadata.string(), tree);
        boost::optional<int64_t> current(
          tree.get_optional<int64_t>("current"));
        if(current)
          {
            current_generation = current.value();
          }
        else
          {
            SDPB_RUNTIME_ERROR("Invalid or missing element 'current' in ",
                               metadata);
          }
        boost::optional<int64_t> backup(tree.get_optional<int64_t>("backup"));
        if(backup)
          {
            SDPB_ASSERT(backup.value() != current_generation,
                        "Current and backup checkpoint are identical in ",
                        metadata);
            backup_generation = backup.value();
          }
        checkpoint_precision
          = tree.get<int64_t>("options.precision_actual", current_precision);
      }
  });

  mpi::Broadcast(current_generation, 0, mpi::COMM_WORLD);
  mpi::Broadcast(checkpoint_precision, 0, mpi::COMM_WORLD);

  const auto get_checkpoint_path_for_rank
    = [&checkpoint_directory, &current_generation](const int mpi_rank) {
        const auto filename = current_generation == -1
                                ? "checkpoint." + std::to_string(mpi_rank)
                                : "checkpoint_"
                                    + std::to_string(current_generation) + "_"
                                    + std::to_string(mpi_rank);
        return checkpoint_directory / filename;
      };

  {
    // Check that all checkpoint files exist and there are no extra files.
    // all_files_exist = true if checkpoint files exist for all ranks=0..n-1
    // all_files_exist = false if no checkpoint files exist (for brevity, we check rank=0 only)
    // An error is thrown if there are extra files (we check for rank=n)
    bool all_files_exist = false;
    // Check only on rank=0 to avoid extra filesystem load.
    rethrow_on_all_processes("Looking for checkpoint files", [&] {
      if(mpi::Rank() != 0)
        return;
      // check rank=0
      const auto path_0 = get_checkpoint_path_for_rank(0);
      if(exists(path_0))
        {
          // First of all: another version of SDPB may also have run with
          // another number of processes
          std::ifstream stream(path_0, std::ios::binary);
          SDPB_ASSERT(stream.good(), "Cannot open ", path_0);
          check_checkpoint_header(stream);

          // check rank=1..n-1
          for(int rank = 1; rank < mpi::Size(); ++rank)
            {
              const auto curr_path = get_checkpoint_path_for_rank(rank);
              if(!exists(curr_path))
                {
                  SDPB_RUNTIME_ERROR(
                    "Cannot find checkpoint file for MPI rank=", rank, ": ",
                    curr_path);
                }
            }
          all_files_exist = true;

          // Check rank=n (should not exist)
          const auto out_of_bound_path
            = get_checkpoint_path_for_rank(mpi::Size());
          if(exists(out_of_bound_path))
            {
              SDPB_RUNTIME_ERROR(
                "Checkpoint should contain only files for MPI ranks from 0 "
                "to ",
                mpi::Size() - 1,
                ", but found unexpected checkpoint file: ", out_of_bound_path);
            }
        }

      if(!all_files_exist && current_generation != -1)
        {
          // Checkpoint should exist in this case
          SDPB_RUNTIME_ERROR("Cannot find checkpoint file: ", path_0);
        }
    });
    mpi::Broadcast(all_files_exist, 0, mpi::COMM_WORLD);
    if(!all_files_exist && current_generation == -1)
      return false;
  }
  SDPB_ASSERT(checkpoint_precision == current_precision,
              "The binary checkpoint in ", checkpoint_directory,
              " was written with precision ", checkpoint_precision,
              ", the current precision is ", current_precision,
              " (rounded up to multiples of ", GMP_NUMB_BITS, " bits)");

  const fs::path checkpoint_file_path
    = get_checkpoint_path_for_rank(mpi::Rank());

  // Update generations
  if(current_generation != -1)
    {
      solver.current_generation = current_generation;
      mpi::Broadcast(backup_generation, 0, mpi::COMM_WORLD);
    }
  else
    {
      current_generation = 0;
    }

  rethrow_on_all_processes("Reading binary checkpoint", [&] {
    std::ifstream checkpoint_stream(checkpoint_file_path, std::ios::binary);
    SDPB_ASSERT(checkpoint_stream.good(), "Cannot open ",
                checkpoint_file_path);
    if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
      {
        Output("Loading binary checkpoint from : ", checkpoint_directory);
      }
    check_checkpoint_header(checkpoint_stream);
    load_local_binary_data(solver, checkpoint_stream);
  });
  solver.current_generation = current_generation;
  if(backup_generation != -1)
    {
      solver.backup_generation = backup_generation;
    }
  return true;
}
}
