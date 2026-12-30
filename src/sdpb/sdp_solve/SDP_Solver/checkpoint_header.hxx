#pragma once

#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/matrix/with_words.hxx"
#include "sdpb/sdpb_util/BuildString.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include <charconv>
#include <filesystem>
#include <istream>
#include <string>
#include <vector>

namespace Sdpb
{
// The precision of the numbers in a checkpoint that this run writes. It can
// exceed --precision, since a matrix has as many words as the next larger
// compiled number.
inline int checkpoint_precision()
{
  return GMP_NUMB_BITS * (words_for_precision(gmp::Precision()) - 1);
}

// precision: of the numbers
inline std::string
checkpoint_header(const std::vector<size_t> &block_indices,
                  const int precision, const int rank = mpi::Rank(),
                  const int processes = mpi::Size())
{
  std::string result
    = BuildString("SDPB checkpoint, format 3, precision ", precision,
                  ", process ", rank, " of ", processes, ", blocks");
  for(const size_t index : block_indices)
    result += " " + std::to_string(index);
  return result + "\n";
}

// Only the number of writers is unknown. Read it from the first header
// and rewind so the caller can compare the entire header with the writer's.
inline int checkpoint_processes(std::istream &stream, const int precision,
                                const std::filesystem::path &path)
{
  const auto prefix = BuildString("SDPB checkpoint, format 3, precision ",
                                  precision, ", process 0 of ");
  std::string line(128, ' ');
  stream.getline(line.data(), std::streamsize(line.size()), '\n');
  // A longer header is normal. Only the prefix and count must fit here.
  stream.clear();
  stream.seekg(0);
  int processes = 0;
  const auto end = line.data() + line.size();
  const auto count
    = std::from_chars(line.data() + prefix.size(), end, processes);
  SDPB_ASSERT(line.compare(0, prefix.size(), prefix) == 0
                && count.ec == std::errc{} && processes > 0 && count.ptr != end
                && *count.ptr == ',',
              path, ": invalid checkpoint header, expected ", prefix, "...");
  return processes;
}
}
