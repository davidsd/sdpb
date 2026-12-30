#pragma once

#include "checkpoint_metadata.hxx"
#include "checkpoint_header.hxx"
#include "checkpoint_matrix.hxx"
#include "sdpb/sdpb_util/Problem_Record.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/make_directories.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"
#include "sdpb/sdpb_version.hxx"

#include <filesystem>
#include <fstream>
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>
#include <deque>
#include <sstream>
#include <boost/property_tree/json_parser.hpp>

namespace Sdpb
{
// Only a completed export of the current generation can be retired.
// A directory that merely contains a checkpoint need not be ours.
inline void retire_original_checkpoint(const std::filesystem::path &parent,
                                       const int64_t generation)
{
  namespace fs = std::filesystem;
  const auto home = parent / "home";
  if(!is_directory(symlink_status(home))
     || !is_regular_file(symlink_status(home / "checkpoint.json")))
    return;
  std::ifstream file(home / "checkpoint.json");
  rapidjson::IStreamWrapper input(file);
  rapidjson::Document metadata;
  metadata.ParseStream(input);
  if(!metadata.IsObject() || !metadata.HasMember("original_of")
     || !metadata["original_of"].IsInt64()
     || metadata["original_of"].GetInt64() != generation
     || !metadata.HasMember("processes") || !metadata["processes"].IsInt())
    return;
  const auto retired = parent / ("home.old-" + std::to_string(generation));
  SDPB_ASSERT(!exists(symlink_status(retired)), "Move aside ", retired);
  rename(home, retired);
  // Preserve all its files. Matching generation numbers alone cannot
  // establish that this invocation wrote or loaded the export.
}

// Each process writes its own file. If one of them fails, all processes
// throw, and the metadata still names the previous checkpoint of the folder,
// from this run or from another one. No file of that checkpoint is touched.
// problem: what the state refers to, if it is known.
// Collective.
template <class TSolver>
void save_binary_checkpoint(
  const std::filesystem::path &checkpoint_directory,
  const std::vector<size_t> &block_indices, const Verbosity &verbosity,
  const boost::property_tree::ptree &parameter_properties,
  const std::optional<Problem_Record> &problem, const TSolver &solver,
  std::deque<std::filesystem::path> &written,
  const std::optional<int64_t> original_of = std::nullopt)
{
  if(checkpoint_directory.empty())
    {
      return;
    }
  const int rank = mpi::Rank();
  rethrow_on_all_processes("Creating checkpoint directory", [&] {
    if(rank == 0)
      make_directories(checkpoint_directory);
  });

  const auto previous = read_checkpoint_metadata(checkpoint_directory);
  // A kill can leave any subset of the next generation. Skip occupied
  // numbers, including an extra rank file that would fail the reader's
  // process-count check after a restart with fewer processes.
  int64_t generation = previous.current.value_or(0);
  int occupied;
  do
    {
      SDPB_ASSERT(generation < INT64_MAX - 1, "No free checkpoint generation");
      ++generation;
      rethrow_on_all_processes("Checking checkpoint destinations", [&] {
        const auto taken = [&](int r) {
          return exists(symlink_status(
            checkpoint_path(checkpoint_directory, generation, r)));
        };
        occupied = taken(rank) || (rank == 0 && taken(mpi::Size()));
      });
  } while(mpi::AllReduce(occupied, mpi::MAX));
  const auto path = checkpoint_path(checkpoint_directory, generation, rank);

  rethrow_on_all_processes("Writing checkpoint", [&] {
    if(verbosity >= Verbosity::regular && rank == 0)
      {
        std::cout << "Saving checkpoint to    : " << checkpoint_directory
                  << '\n';
      }
    const size_t max_retries(10);
    for(size_t attempt = 1;; ++attempt)
      {
        std::ofstream checkpoint_stream(path, std::ios::binary);
        checkpoint_stream << checkpoint_header(block_indices,
                                               checkpoint_precision());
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
    const auto new_path
      = unused_checkpoint_path(checkpoint_directory / "checkpoint_new.json");
    std::ofstream metadata(new_path);
    metadata << "{\n    \"current\": " << generation << ",\n";
    metadata << "    \"element_bits\": " << checkpoint_precision() << ",\n";
    if(original_of)
      metadata << "    \"original_of\": " << *original_of
               << ",\n    \"processes\": " << mpi::Size() << ",\n";
    if(previous.current)
      metadata << "    \"backup\": " << *previous.current << ",\n";
    if(problem.has_value())
      metadata << "    \"problem\": " << to_json(problem.value()) << ",\n";
    metadata << "    \"version\": \"" << SDPB_VERSION_STRING
             << "\",\n    \"options\": \n";
    boost::property_tree::write_json(metadata, parameter_properties);
    metadata << "}\n";
    metadata.close();
    SDPB_ASSERT(metadata.good(), "Error writing ", new_path);
    if(previous.current)
      retire_original_checkpoint(checkpoint_directory, *previous.current);
    rename(new_path, checkpoint_directory / "checkpoint.json");
  });

  // Keep the latest two generations. A previous run's backup or an
  // additional rank file in this directory need not belong to us.
  rethrow_on_all_processes("Retiring a checkpoint", [&] {
    const auto file = absolute(path);
    if(!written.empty() && written.back().parent_path() != file.parent_path())
      written.clear();
    written.push_back(file);
    if(written.size() > 2)
      {
        remove(written.front());
        written.pop_front();
      }
  });
}
}
