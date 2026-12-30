#pragma once

#include "checkpoint_header.hxx"
#include "checkpoint_matrix.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"
#include "sdpb/sdpb_version.hxx"

#include <filesystem>
#include <fstream>
#include <sstream>
#include <boost/property_tree/json_parser.hpp>

namespace Sdpb
{
// Each process writes its own file. If one of them fails, all processes
// throw, the metadata still names the previous checkpoint, and the solver
// keeps its generation.
// Collective.
template <class TSolver>
void save_binary_checkpoint(
  const std::filesystem::path &checkpoint_directory,
  const Verbosity &verbosity,
  const boost::property_tree::ptree &parameter_properties, TSolver &solver)
{
  namespace fs = std::filesystem;
  if(checkpoint_directory.empty())
    {
      return;
    }
  const int rank = mpi::Rank();
  const auto checkpoint_path = [&](const int64_t generation) {
    return checkpoint_directory
           / ("checkpoint_" + std::to_string(generation) + "_"
              + std::to_string(rank));
  };
  const int64_t current_generation = solver.current_generation;
  const int64_t next_generation = current_generation + 1;

  rethrow_on_all_processes("Creating checkpoint directory", [&] {
    if(rank == 0)
      create_directories(checkpoint_directory);
  });

  rethrow_on_all_processes("Writing checkpoint", [&] {
    if(solver.backup_generation)
      remove(checkpoint_path(solver.backup_generation.value()));
    if(verbosity >= Verbosity::regular && rank == 0)
      {
        std::cout << "Saving checkpoint to    : " << checkpoint_directory
                  << '\n';
      }
    const auto path = checkpoint_path(next_generation);
    const size_t max_retries(10);
    for(size_t attempt = 1;; ++attempt)
      {
        std::ofstream checkpoint_stream(path, std::ios::binary);
        checkpoint_stream << checkpoint_header();
        write_binary_checkpoint_data(checkpoint_stream, solver);
        checkpoint_stream.close();
        if(checkpoint_stream.good())
          break;
        SDPB_ASSERT(attempt < max_retries, "Error writing checkpoint file ",
                    path, ":  Exceeded max retries.");
        std::cerr << BuildString("Error writing checkpoint file '", path,
                                 "'.  Retrying ", attempt + 1, "/",
                                 max_retries, "\n")
                  << std::flush;
      }
  });

  rethrow_on_all_processes("Writing checkpoint metadata", [&] {
    if(rank != 0)
      return;
    const auto new_path = checkpoint_directory / "checkpoint_new.json";
    std::ofstream metadata(new_path);
    metadata << "{\n    \"current\": " << next_generation << ",\n";
    // The first checkpoint has no backup
    if(exists(checkpoint_path(current_generation)))
      metadata << "    \"backup\": " << current_generation << ",\n";
    metadata << "    \"version\": \"" << SDPB_VERSION_STRING
             << "\",\n    \"options\": \n";
    boost::property_tree::write_json(metadata, parameter_properties);
    metadata << "}\n";
    metadata.close();
    SDPB_ASSERT(metadata.good(), "Error writing ", new_path);
    rename(new_path, checkpoint_directory / "checkpoint.json");
  });

  solver.backup_generation = current_generation;
  solver.current_generation = next_generation;
}
}
