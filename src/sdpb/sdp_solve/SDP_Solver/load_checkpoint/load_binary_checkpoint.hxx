#pragma once

#include "sdpb/sdp_solve/SDP_Solver/checkpoint_metadata.hxx"
#include "sdpb/sdp_solve/SDP_Solver/checkpoint_header.hxx"
#include "sdpb/sdp_solve/SDP_Solver/checkpoint_matrix.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"
#include "sdpb/sdpb_util/Verbosity.hxx"

#include <algorithm>
#include <filesystem>
#include <fstream>

namespace Sdpb
{
// One file of the saved generation. Each process reads its own matrices
// directly into the new layout. The sizes of the others follow from the SDP,
// not from unchecked lengths in a file.
class Checkpoint_Reader
{
  std::istream &stream;
  const mp_bitcnt_t bits;
  const size_t element_bytes;
  const std::vector<size_t> &saved, &local;
  std::vector<uint8_t> &common;

public:
  Checkpoint_Reader(std::istream &stream, const mp_bitcnt_t bits,
                    const std::vector<size_t> &saved,
                    const std::vector<size_t> &local,
                    std::vector<uint8_t> &common)
      : stream(stream),
        bits(bits),
        element_bytes(BigFloat(0, bits).SerializedSize()),
        saved(saved),
        local(local),
        common(common)
  {}

  // Each writer saved the same vector. A mismatch can mean that two
  // generations have been mixed. Do not choose one of them silently.
  // Only filenames record the generation, so a renamed file with the
  // same vector cannot be distinguished this way.
  void read_vector(Matrix &matrix, const int rank)
  {
    auto bytes = read_checkpoint_elements(stream, matrix, bits);
    if(rank == 0)
      {
        common = std::move(bytes);
        set_checkpoint_elements(common, matrix, bits);
      }
    else
      SDPB_ASSERT(common == bytes,
                  "The replicated vector differs from process 0");
  }

  // One matrix per block, or two for the two parities of a polynomial.
  template <class Elements>
  void read_blocks(std::vector<Matrix> &blocks, const size_t per_block,
                   const Elements &elements)
  {
    struct Pending
    {
      Matrix &matrix;
      std::vector<uint8_t> bytes;
    };
    std::vector<Pending> batch;
    size_t bytes = 0;
    const auto decode = [&] {
      parallel_for(batch.size(), [&](const size_t i) {
        set_checkpoint_elements(batch[i].bytes, batch[i].matrix, bits);
      });
      batch.clear();
      bytes = 0;
    };

    std::streamoff skip = 0;
    for(const size_t block : saved)
      {
        const auto it = std::lower_bound(local.begin(), local.end(), block);
        for(size_t i = 0; i < per_block; ++i)
          {
            const size_t size = elements(block, i) * element_bytes;
            if(it == local.end() || *it != block)
              {
                skip += 2 * sizeof(int64_t) + size;
                continue;
              }
            if(skip)
              stream.seekg(skip, std::ios::cur);
            skip = 0;
            auto &matrix = blocks.at((it - local.begin()) * per_block + i);
            if(!batch.empty() && bytes + size > checkpoint_batch_bytes)
              decode();
            batch.push_back(
              {matrix, read_checkpoint_elements(stream, matrix, bits)});
            bytes += size;
          }
      }
    if(skip)
      stream.seekg(skip, std::ios::cur);
    if(!batch.empty())
      decode();
  }
};

// Collective. Do all local I/O before agreeing on success, including on
// processes that own no blocks.
template <class Layout, class Read_Data>
std::optional<int64_t>
load_binary_checkpoint(const std::filesystem::path &directory,
                       const std::vector<size_t> &block_indices,
                       const Layout &layout, const Verbosity &verbosity,
                       const Read_Data &read_data)
{
  namespace fs = std::filesystem;
  const auto metadata = read_checkpoint_metadata(directory);
  if(!metadata.current)
    {
      rethrow_on_all_processes("Looking for checkpoint files", [&] {
        if(mpi::Rank() == 0 && exists(directory / "checkpoint.0"))
          SDPB_RUNTIME_ERROR("This binary checkpoint was written by an "
                             "earlier version of SDPB. "
                             "Only its text checkpoints can be read "
                             "(--writeSolution=x,y,X,Y).");
      });
      return std::nullopt;
    }

  rethrow_on_all_processes("Reading binary checkpoint", [&] {
    const auto file = [&](const int rank) {
      return checkpoint_path(directory, *metadata.current, rank);
    };
    SDPB_ASSERT(metadata.precision, "Missing element_bits in ",
                directory / "checkpoint.json");
    const int bits = *metadata.precision;
    std::ifstream first(file(0), std::ios::binary);
    SDPB_ASSERT(first.good(),
                "Cannot find checkpoint file or open it: ", file(0));
    const int processes = checkpoint_processes(first, bits, file(0));
    // Bound the allocation by the actual files, even if the count is corrupt.
    for(int rank = 1; rank < processes; ++rank)
      SDPB_ASSERT(exists(file(rank)),
                  "Cannot find checkpoint file: ", file(rank));
    SDPB_ASSERT(!exists(file(processes)),
                "Found unexpected checkpoint file: ", file(processes));

    // Reproduce the writer's distribution. Coverage and dimensions alone
    // would miss a swap of blocks of the same size between two files.
    const auto saved = layout(processes);
    std::vector<uint8_t> common;
    for(int rank = 0; rank < processes; ++rank)
      {
        const auto path = file(rank);
        auto stream = rank == 0 ? std::move(first)
                                : std::ifstream(path, std::ios::binary);
        SDPB_ASSERT(stream.good(), "Cannot open checkpoint file: ", path);
        try
          {
            const auto &blocks = saved.at(rank);
            const auto expected
              = checkpoint_header(blocks, bits, rank, processes);
            std::string actual(expected.size(), ' ');
            stream.read(actual.data(), std::streamsize(actual.size()));
            SDPB_ASSERT(
              stream.good() && actual == expected,
              "Checkpoint header differs from the writer's layout. Expected ",
              expected);
            Checkpoint_Reader reader(stream, bits, blocks, block_indices,
                                     common);
            read_data(reader, rank);
            SDPB_ASSERT(stream.good()
                          && stream.tellg()
                               == std::streamoff(fs::file_size(path)),
                        "Truncated checkpoint or trailing data");
          }
        catch(const std::exception &error)
          {
            throw std::runtime_error(BuildString(path, ": ", error.what()));
          }
      }
    if(verbosity >= Verbosity::regular && mpi::Rank() == 0)
      Output("Loading binary checkpoint from : ", directory);
  });
  return metadata.current;
}
}
