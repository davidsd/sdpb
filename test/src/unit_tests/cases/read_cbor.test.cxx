#include "sdpb/pmp_read/pmp_read.hxx"
#include "sdpb/pmp_read/read_cbor.hxx"

#include <catch2/catch_amalgamated.hpp>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

namespace Sdpb
{
namespace
{
namespace fs = std::filesystem;
const fs::path parts = "test/data/pmp2sdp/cbor";
bool all_blocks(size_t)
{
  return true;
}

std::string contents(const fs::path &path)
{
  std::ifstream in(path, std::ios::binary);
  REQUIRE(in.good());
  return {std::istreambuf_iterator<char>(in), {}};
}

struct Temporary_Part
{
  std::string directory
    = (fs::temp_directory_path() / "sdpb-parts-XXXXXX").string();

  Temporary_Part() { REQUIRE(mkdtemp(directory.data()) != nullptr); }
  ~Temporary_Part()
  {
    std::error_code error;
    fs::remove_all(directory, error);
  }

  fs::path write(const std::string &bytes) const
  {
    const auto path = fs::path(directory) / "part.cbor";
    std::ofstream out(path, std::ios::binary);
    out << bytes;
    out.close();
    REQUIRE(out.good());
    return path;
  }
};
}

// Written by SDPB.Write.savePartValue at 768 bits. Compare with the
// defining dyadics, including both signs of a mantissa larger than 64 bits.
TEST_CASE("CBOR parts from Haskell", "[cbor]")
{
  const auto files = collect_files_expanding_nsv(parts / "parts.nsv");
  REQUIRE(files.size() == 3);
  CHECK_FALSE(cbor_matrix_count(files.at(0)));
  CHECK_FALSE(cbor_matrix_count(files.at(1)));
  CHECK(cbor_matrix_count(files.at(2)) == 2);
  const auto objective = read_cbor(files.at(0), all_blocks);
  const auto normalization = read_cbor(files.at(1), all_blocks);
  const BigFloat large("1208925819614629174706177");
  CHECK(objective.objective.value() == std::vector<BigFloat>{large, -large});
  CHECK(normalization.normalization.value() == std::vector<BigFloat>{1, 0});

  const auto result = read_cbor(files.at(2), all_blocks);
  REQUIRE(result.num_blocks == 2);
  const auto &polynomial = result.blocks.at(0);
  CHECK(polynomial.label == "gap");
  CHECK(polynomial.prefactor->base == Boost_Float("0.5"));
  CHECK(polynomial.prefactor->constant == 1);
  CHECK(polynomial.prefactor->poles == std::vector<Boost_Float>{-2, -1, -1});
  CHECK(polynomial.reduced_prefactor->poles == std::vector<Boost_Float>{-1});
  const auto &entries = polynomial.polynomials;
  REQUIRE(entries.Width() == 2);
  REQUIRE(entries.Height() == 2);
  for(size_t row = 0; row < 2; ++row)
    for(size_t column = 0; column < 2; ++column)
      {
        const auto &cell = entries(row, column);
        REQUIRE(cell.size() == 2);
        CHECK(cell.at(0).coefficients
              == std::vector<BigFloat>{BigFloat(1 + row + column), -0.5});
        CHECK(cell.at(1).coefficients == std::vector<BigFloat>{0});
      }

  const auto &sample = result.blocks.at(1);
  CHECK(sample.label == "gap");
  CHECK(sample.interval->endpoints().lower == "0.25");
  CHECK(sample.interval->endpoints().upper == "1.0");
  CHECK(sample.sample_points.value() == std::vector<BigFloat>{0.25, 0.5});
  CHECK(sample.sampled_values.value()(0, 0) == Sampled_Vector{{3, -4}, {}});
  const auto selected
    = read_cbor(files.at(2), [](const size_t i) { return i == 1; });
  CHECK(selected.num_blocks == 2);
  REQUIRE(selected.blocks.size() == 1);
  CHECK(selected.blocks.at(1).sampled_values.value()(0, 0)
        == Sampled_Vector{{3, -4}, {}});
}

TEST_CASE("CBOR part errors identify the input", "[cbor]")
{
  Temporary_Part part;
  const auto original = contents(parts / "objective.cbor");
  const auto refused = [&](const std::string &bytes) {
    const auto path = part.write(bytes);
    CHECK_THROWS_WITH(read_cbor(path, all_blocks),
                      Catch::Matchers::ContainsSubstring(path.string()));
  };
  refused(original.substr(0, original.size() - 1));
  refused(original + "x");
  using namespace std::string_literals;
  const auto prefix = original.substr(0, original.find("precision") + 9);
  const auto zero = "iobjective\x81\x00"s;
  const auto header = prefix + "\x19\x03\x00iobjective"s;
  const auto one = "\x81\xc5\x82\x00\x01"s;
  // Change a single field at a time. With a zero objective there is no
  // nonzero mantissa to fail a second test of the declared precision.
  CHECK(read_cbor(part.write(header + one), all_blocks).objective->at(0) == 1);
  const std::pair<const char *, std::string> invalid[] = {
    {"tag", "\xd9\xd9\xf8" + original.substr(3)},
    {"version key", std::string(original).replace(5, 7, "versiom")},
    {"version", std::string(original).replace(12, 1, 1, '\x02')},
    {"precision key", std::string(original).replace(14, 9, "precisiom")},
    {"zero precision", prefix + '\0' + zero},
    {"precision overflow", prefix + "\x1a\x80\x00\x00\x00"s + zero},
    {"array overflow", header + "\x9b\xff\xff\xff\xff\xff\xff\xff\xff"},
    {"indefinite array", header + "\x9f\x00\xff"s},
    {"decimal fraction", header + "\x81\xc4\x82\x00\x01"s},
    {"mantissa tag", header + "\x81\xc5\x82\x00\xc4\x41\x01"s},
    {"zero mantissa", header + "\x81\xc5\x82\x00\x00"s},
    {"mantissa too wide", prefix + "\x01iobjective\x81\xc5\x82\x00\x02"s},
    {"exponent overflow", header + "\x81\xc5\x82\x1a\x80\x00\x00\x00\x01"s},
  };
  for(const auto &[field, bytes] : invalid)
    {
      INFO(field);
      refused(bytes);
    }

  // The PMP handlers reject the wrong shape even with a large nesting depth.
  refused(header + std::string(4096, '\x81') + '\0');
  const auto matrices = contents(parts / "constraint.cbor");
  const auto unknown = part.write(
    std::string(matrices).replace(matrices.find("label"), 5, "labex"));
  CHECK_THROWS_WITH(read_cbor(unknown, all_blocks),
                    Catch::Matchers::ContainsSubstring("at byte ")
                      && Catch::Matchers::ContainsSubstring("field labex"));
  for(const auto field : {"samplePoints", "interval"})
    {
      INFO(field);
      const auto point = matrices.find("d0.25", matrices.find(field));
      REQUIRE(point != std::string::npos);
      for(const auto &replacement :
          {"\x00"s, "\xc5\x82\x21\x01"s, "cinf"s, "d-inf"s, "h0.1\0junk"s})
        refused(std::string(matrices).replace(point, 5, replacement));
    }
  refused(std::string(matrices).replace(matrices.find("gap"), 1, 1, '\xff'));
  for(const auto &key : {"prefactor"s, "reducedPrefactor"s})
    {
      const auto map = matrices.find(key) + key.size();
      REQUIRE(matrices.at(map) == '\xa3');
      for(const auto &field : {"dbase"s, "hconstant"s, "epoles"s})
        {
          CAPTURE(key, field);
          auto incomplete = matrices;
          incomplete.at(map) = '\xa2';
          // Each dyadic here uses four bytes, including the tag.
          const auto start = matrices.find(field, map);
          const auto length = field != "epoles"    ? 4
                              : key == "prefactor" ? 13
                                                   : 5;
          incomplete.erase(start, field.size() + length);
          refused(incomplete);
        }
    }
  const auto extra_field = [&](size_t map, const std::string &entry) {
    auto changed = matrices;
    REQUIRE(changed.at(map) == '\xa4');
    changed.at(map) = '\xa5';
    refused(changed.insert(map + 1, entry));
  };
  extra_field(matrices.find("elabelcgap") - 1, "elabelcgap");
  extra_field(matrices.find("elabelcgap") - 1, "kmaxNumPoles\x60");
  // An empty polynomial array still conflicts with sampledValues.
  extra_field(matrices.rfind("elabelcgap") - 1, "kpolynomials\x80");

  // A legal change of one coefficient must be visible to the comparison.
  auto changed = original;
  changed.back() ^= 1;
  const auto before = read_cbor(parts / "objective.cbor", all_blocks);
  const auto after = read_cbor(part.write(changed), all_blocks);
  CHECK(before.objective->at(0) == after.objective->at(0));
  CHECK(after.objective->at(1) == before.objective->at(1) - 1);
}
}
