#include "sdpb/sdpb_util/share_processors.hxx"
#include "test_util/diff.hxx"

#include <catch2/catch_amalgamated.hpp>

namespace Sdpb
{
using Test_Util::REQUIRE_Equal::diff;

TEST_CASE("share_processors")
{
  using Sets = std::vector<std::vector<bool>>;
  const std::vector<bool> none(48, false), all(48, true);
  auto first_half = none, first_two = none;
  std::fill_n(first_half.begin(), 24, true);
  std::fill_n(first_two.begin(), 2, true);
  auto second_half = first_half;
  second_half.flip();

  // One process
  DIFF(share_processors(Sets{all}), std::vector<int>{48});
  // Bound to sockets
  DIFF(share_processors(Sets{first_half, second_half}),
       (std::vector<int>{24, 24}));
  // Not bound
  DIFF(share_processors(Sets{all, all, all}), (std::vector<int>{16, 16, 16}));
  DIFF(share_processors(Sets(5, all)), std::vector<int>(5, 9));
  // Bound in pairs
  DIFF(share_processors(Sets{first_half, first_half, second_half}),
       (std::vector<int>{12, 12, 24}));
  // More processes than processors
  DIFF(share_processors(Sets(5, first_two)), std::vector<int>(5, 1));
}
}
