#pragma once

#include "sdpb/matrix/with_words.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>
#include <boost/property_tree/json_parser.hpp>

namespace Sdpb
{
// The complete checkpoints in a folder, as its checkpoint.json names them.
// The files of generation g are checkpoint_g_0, checkpoint_g_1, ...,
// one for each process.
struct Checkpoint_Metadata
{
  std::optional<int64_t> current;
  // Of the stored numbers. Earlier versions of SDPB didn't record it
  std::optional<int> precision;
};

inline std::filesystem::path
checkpoint_path(const std::filesystem::path &checkpoint_directory,
                const int64_t generation, const int rank)
{
  return checkpoint_directory
         / ("checkpoint_" + std::to_string(generation) + "_"
            + std::to_string(rank));
}

// Leave interrupted writes and unrelated files intact.
inline std::filesystem::path
unused_checkpoint_path(const std::filesystem::path &path)
{
  auto candidate = path;
  for(size_t i = 0; exists(symlink_status(candidate)); ++i)
    candidate = path.string() + "." + std::to_string(i);
  return candidate;
}

// There is no current generation if there is no checkpoint.json.
// Collective.
inline Checkpoint_Metadata
read_checkpoint_metadata(const std::filesystem::path &checkpoint_directory)
{
  constexpr int64_t none = -1;
  int64_t current = none;
  // element_bits in the file. 0 if there is none
  int precision = 0;
  rethrow_on_all_processes("Reading checkpoint metadata", [&] {
    const auto metadata = checkpoint_directory / "checkpoint.json";
    if(mpi::Rank() != 0 || !exists(metadata))
      return;
    boost::property_tree::ptree tree;
    boost::property_tree::read_json(metadata.string(), tree);
    current = tree.get<int64_t>("current", none);
    // A save writes the generation after it
    SDPB_ASSERT(current >= 0 && current < INT64_MAX,
                "Invalid or missing element 'current' in ", metadata);
    if(tree.count("element_bits"))
      {
        precision = tree.get<int>("element_bits");
        SDPB_ASSERT(precision > 0 && precision <= max_precision
                      && precision % GMP_NUMB_BITS == 0,
                    "Invalid element_bits in ", metadata);
      }
  });
  mpi::Broadcast(current, 0, mpi::COMM_WORLD);
  mpi::Broadcast(precision, 0, mpi::COMM_WORLD);

  Checkpoint_Metadata result;
  if(precision != 0)
    result.precision = precision;
  if(current != none)
    result.current = current;
  return result;
}
}
