#include "sdpb/sdpb_util/gather_bytes.hxx"

#include <catch2/catch_amalgamated.hpp>

namespace Sdpb
{
TEST_CASE("gather_bytes")
{
  // Rank r has r + 1 times the letter 'a' + r, and rank 0 nothing in the
  // second case
  const auto comm = mpi::COMM_WORLD;
  const bool is_empty_on_root = GENERATE(false, true);
  CAPTURE(is_empty_on_root);
  const auto bytes_of = [&](const int rank) {
    return is_empty_on_root && rank == 0
             ? std::vector<char>()
             : std::vector<char>(rank + 1, static_cast<char>('a' + rank));
  };
  std::vector<char> expected;
  for(int rank = 0; rank < comm.Size(); ++rank)
    for(const char byte : bytes_of(rank))
      expected.push_back(byte);

  const auto local = bytes_of(comm.Rank());
  REQUIRE(all_gather_bytes(local, comm) == expected);
  REQUIRE(gather_bytes(local, comm)
          == (comm.Rank() == 0 ? expected : std::vector<char>()));
}
}
