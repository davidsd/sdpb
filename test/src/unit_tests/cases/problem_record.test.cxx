#include <catch2/catch_amalgamated.hpp>
#include "sdpb/sdpb_util/Problem_Record.hxx"

#include <algorithm>
#include <functional>
#include <string>
#include <utility>

namespace Sdpb
{
// What SDPB compares when it loads a state (sdpb/sdpb_util/Problem_Record.hxx)

namespace
{
Problem_Record make_record()
{
  Problem_Record result;
  result.eliminated = 7;
  result.sdp = "/some \"path\"/sdp";
  result.blocks = {{"a.json", 0, 2, 5},
                   {"a.json", 1, 1, 4},
                   {"b.json", 0, 1, 4},
                   {"b.json", 1, 1, 1}};
  return result;
}

Problem_Record round_trip(const Problem_Record &record)
{
  rapidjson::Document document;
  document.Parse(("{\"problem\": " + to_json(record) + "}").c_str());
  REQUIRE(!document.HasParseError());
  const auto result = read_problem_record(document);
  REQUIRE(result.has_value());
  return result.value();
}
}

TEST_CASE("Problem_Record: JSON")
{
  const auto record = make_record(), copy = round_trip(record);
  REQUIRE(to_json(copy) == to_json(record));
  REQUIRE(copy.eliminated == 7);
  REQUIRE(copy.sdp == record.sdp);

  auto without_normalization = record;
  without_normalization.eliminated.reset();
  REQUIRE(!round_trip(without_normalization).eliminated.has_value());

  rapidjson::Document document;
  document.Parse("{\"num_blocks\": 1}");
  REQUIRE(!read_problem_record(document).has_value());
  document.Parse("{\"problem\": {\"version\": 2}}");
  REQUIRE_THROWS(read_problem_record(document));
  document.Parse("{\"problem\": {\"version\": 1, \"points\": \"file\"}}");
  REQUIRE_THROWS(read_problem_record(document));
}

TEST_CASE("Problem_Record: differences")
{
  using Catch::Matchers::ContainsSubstring;
  const auto sdp = make_record();
  REQUIRE(!find_difference(sdp, sdp).has_value());
  REQUIRE(!has_other_files(sdp, sdp));

  SECTION("Each entry alone")
  {
    struct Case
    {
      std::function<void(Problem_Record &)> change;
      std::string message;
    };
    const auto test = GENERATE(values<Case>({
      {[](auto &r) { r.blocks.pop_back(); },
       "number of blocks: 3 in the state, 4 in the SDP"},
      {[](auto &r) { r.blocks[1].dim = 3; },
       "block 1 (matrix 1 of a.json): dimension: 3 in the state, 1 in the "
       "SDP"},
      {[](auto &r) { r.blocks[0].num_points = 6; },
       "block 0 (matrix 0 of a.json): number of points: 6 in the "
       "state, 5 in the SDP"},
      {[](auto &r) { r.eliminated = 3; },
       "leaves out of y: 3 in the state, 7 in the SDP"},
    }));
    auto state = sdp;
    test.change(state);
    const auto difference = find_difference(state, sdp);
    REQUIRE(difference.has_value());
    REQUIRE_THAT(difference.value(), ContainsSubstring(test.message));
  }

  SECTION("Two blocks of the same size in the other order")
  {
    auto state = sdp;
    std::swap(state.blocks[1], state.blocks[2]);
    REQUIRE_THAT(find_difference(state, sdp).value(),
                 ContainsSubstring("order of the blocks: block 1: matrix 0 of "
                                   "b.json in the state, matrix 1 of a.json "
                                   "in the SDP"));
  }

  SECTION("What is no difference")
  {
    auto state = sdp;
    state.sdp = "elsewhere";
    REQUIRE(!find_difference(state, sdp).has_value());
    REQUIRE(!has_other_files(state, sdp));
    state.blocks[2].file = "c.json";
    REQUIRE(!find_difference(state, sdp).has_value());
    REQUIRE(has_other_files(state, sdp));
  }
}
}
