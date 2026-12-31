#include "sdpb/pmp2sdp/Output_SDP/sampling_teams.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <utility>
#include <vector>

namespace Sdpb
{
TEST_CASE("sampling_teams")
{
  using Teams = std::vector<std::vector<int>>;
  // (block, its owner)
  const std::vector<std::pair<size_t, int>> blocks{
    {4, 1}, {8, 0}, {9, 1}, {11, 0}};
  SECTION("equal blocks have no helpers")
  {
    REQUIRE(sampling_teams(2, blocks, {1, 1, 1, 1})
            == Teams{{1}, {0}, {1}, {0}});
  }
  SECTION("two large blocks with the same owner share the other ranks")
  {
    // A block without polynomials to sample costs nothing
    const auto teams = sampling_teams(4, blocks, {10, 0, 10, 0});
    REQUIRE(teams.at(0).size() == 2);
    REQUIRE(teams.at(2).size() == 2);
    REQUIRE(teams[0].front() == 1);
    REQUIRE(teams[2].front() == 1);
    REQUIRE(teams[0].back() != teams[2].back());
    REQUIRE(teams.at(1) == std::vector<int>{0});
    REQUIRE(teams.at(3) == std::vector<int>{0});
  }
  SECTION("the rank with the least work helps")
  {
    REQUIRE(sampling_teams(4, {{0, 0}, {1, 1}, {2, 2}, {3, 3}}, {3, 10, 2, 1})
            == Teams{{0}, {1, 3}, {2}, {3}});
  }
  SECTION("a cost for each block")
  {
    REQUIRE_THROWS(sampling_teams(2, blocks, {1}));
  }
}
}
