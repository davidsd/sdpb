#include <catch2/catch_amalgamated.hpp>
#include "sdpb/sdpb_util/Problem_Record.hxx"

#include <array>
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
  result.points = "poleQuadrature";
  result.working_basis_hash = "0123456789abcdef";
  result.eliminated = 7;
  result.sdp = "/some \"path\"/sdp";
  // label, file, position, dim, num_points, scale_log2, start_measure
  result.blocks = {{"gap", "a.json", 0, 2, 5, 0, "fedcba9876543210"},
                   {"", "a.json", 1, 1, 4, 0, ""},
                   {"", "b.json", 0, 1, 4, 0, ""},
                   {"ope", "b.json", 1, 1, 1, -12, ""}};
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
  REQUIRE(copy.blocks.at(3).scale_log2 == -12);
  REQUIRE(copy.eliminated == 7);
  REQUIRE(copy.sdp == record.sdp);

  using Catch::Matchers::ContainsSubstring;
  // Most blocks have no label. Older programs wrote an empty "name"
  const auto text = to_json(record);
  REQUIRE_THAT(text, ContainsSubstring(R"({"label":"gap","file":"a.json")"));
  REQUIRE_THAT(text, ContainsSubstring(R"({"file":"a.json","position":1)"));
  auto older_text = text;
  older_text.insert(text.find(R"("file":"a.json","position":1)"),
                    R"("name":"",)");
  rapidjson::Document older;
  older.Parse(("{\"problem\": " + older_text + "}").c_str());
  REQUIRE(to_json(read_problem_record(older).value()) == text);

  auto bounded = record;
  bounded.blocks.at(0).domain = "[-2,1] chebyshev";
  const auto saved = round_trip(bounded);
  REQUIRE_FALSE(find_difference(saved, bounded).has_value());
  REQUIRE(find_difference(saved, record).has_value());
  bounded.blocks.at(0).domain = "[-2,2] chebyshev";
  REQUIRE(find_difference(saved, bounded).has_value());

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
      {[](auto &r) { r.blocks[0].label = "other"; },
       "label of block 0: other in the state, gap in the SDP"},
      {[](auto &r) { r.blocks[1].dim = 3; },
       "block 1 (matrix 1 of a.json): dimension: 3 in the state, 1 in the "
       "SDP"},
      {[](auto &r) { r.blocks[0].num_points = 6; },
       "block 0 (gap, matrix 0 of a.json): number of points: 6 in the "
       "state, 5 in the SDP"},
      {[](auto &r) { r.points = "samplePoints"; },
       "rule for the points: samplePoints in the state, "
       "poleQuadrature in the SDP"},
      {[](auto &r) { r.working_basis_hash.clear(); },
       "working basis: none in the state, 0123456789abcdef in the SDP"},
      {[](auto &r) { r.eliminated = 3; },
       "leaves out of y: 3 in the state, 7 in the SDP"},
      {[](auto &r) { r.blocks[0].start_measure_hash.clear(); },
       "block 0 (gap, matrix 0 of a.json): start measure: none in the "
       "state, fedcba9876543210 in the SDP"},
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

  SECTION("The same, and both have the same label")
  {
    auto same_label = sdp;
    same_label.blocks[1].label = same_label.blocks[2].label = "ope";
    REQUIRE(!find_difference(same_label, same_label).has_value());
    auto state = same_label;
    std::swap(state.blocks[1], state.blocks[2]);
    REQUIRE_THAT(find_difference(state, same_label).value(),
                 ContainsSubstring("order of the blocks: block 1: ope, matrix "
                                   "0 of b.json in the state, ope, matrix 1 "
                                   "of a.json in the SDP"));
  }

  SECTION("Advice for a state in another working basis")
  {
    auto state = sdp, plain = sdp;
    state.working_basis_hash = "ffff";
    plain.working_basis_hash.clear();
    REQUIRE_THAT(find_difference(state, sdp).value(),
                 ContainsSubstring("--workingBasisFrom"));
    REQUIRE_THAT(find_difference(state, plain).value(),
                 ContainsSubstring("home/"));
  }

  SECTION("What is no difference")
  {
    auto state = sdp;
    state.sdp = "elsewhere";
    state.blocks[3].scale_log2 = 5;
    // A block with a label can move to another file
    state.blocks[0].file = "c.json";
    REQUIRE(!find_difference(state, sdp).has_value());
    REQUIRE(!has_other_files(state, sdp));
    // Without a label there is only a warning
    state.blocks[2].file = "c.json";
    REQUIRE(!find_difference(state, sdp).has_value());
    REQUIRE(has_other_files(state, sdp));
    // Nor does a label help that two blocks have
    auto same_label = sdp;
    same_label.blocks[1].label = same_label.blocks[2].label = "ope";
    state = same_label;
    state.blocks[2].file = "c.json";
    REQUIRE(!find_difference(state, same_label).has_value());
    REQUIRE(has_other_files(state, same_label));
  }
}
}
