// What pmp2sdp can do beyond the test case "pmp2sdp": encoding points, working
// bases, blocks taken from another SDP, and blocks given by values or by
// tables

#include "integration_tests/common.hxx"
#include "integration_tests/util/Parse_SDP.hxx"
#include "integration_tests/util/Parse_Sdpb_Out_Json.hxx"
#include "sdpb/sdpb_elemental/Boost_Float.hxx"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <regex>
#include <string>
#include <vector>

namespace Sdpb
{
namespace fs = std::filesystem;
using namespace std::string_literals;

namespace
{
using Test_Util::Test_Case_Runner;
using Args = Test_Case_Runner::Named_Args_Map;

std::string read_text(const fs::path &path)
{
  CAPTURE(path);
  std::ifstream is(path, std::ios::binary);
  REQUIRE(is.good());
  return {std::istreambuf_iterator<char>(is), {}};
}

void write_text(const fs::path &path, const std::string &text)
{
  std::ofstream os(path, std::ios::binary);
  os << text;
  REQUIRE(os.good());
}

void write_file_list(const fs::path &path, const std::vector<fs::path> &files)
{
  std::string text;
  for(const auto &file : files)
    text += file.string() + '\0';
  write_text(path, text);
}

// Runs pmp2sdp in the test's output directory, and compares the SDPs
class Converter
{
public:
  explicit Converter(const std::string &name, Args common_args)
      : runner(name), common_args(std::move(common_args))
  {
    fs::create_directories(runner.output_dir);
  }

  [[nodiscard]] fs::path dir() const { return runner.output_dir; }

  fs::path convert(const std::string &name, const fs::path &input,
                   const int num_procs, const Args &args = {}) const
  {
    const auto [sdp, all_args] = arguments(name, input, args);
    runner.create_nested(name).mpi_run(
      {Test_Config::program("pmp2sdp"), all_args}, num_procs);
    return sdp;
  }

  void refuse(const std::string &name, const fs::path &input,
              const std::string &message, const Args &args = {}) const
  {
    const auto [sdp, all_args] = arguments(name, input, args);
    runner.create_nested(name).mpi_run(
      {Test_Config::program("pmp2sdp"), all_args}, 2, 1, message);
  }

  [[nodiscard]] Parse_SDP
  parse(const std::string &name, const fs::path &sdp) const
  {
    return {sdp, runner.create_nested("parse-" + name)};
  }

  void require_close(const fs::path &a, const fs::path &b,
                     const unsigned int precision,
                     const unsigned int diff_precision) const
  {
    Test_Util::REQUIRE_Equal::diff_sdp(a, b, precision, diff_precision,
                                       runner.create_nested("diff"));
  }

private:
  Test_Case_Runner runner;
  Args common_args;

  [[nodiscard]] std::pair<fs::path, Args>
  arguments(const std::string &name, const fs::path &input,
            const Args &args) const
  {
    const auto sdp = runner.output_dir / name;
    Args all_args(args);
    all_args["--input"] = input.string();
    // Unless args has another one
    all_args.insert({"--output", sdp.string()});
    all_args.insert(common_args.begin(), common_args.end());
    return {sdp, all_args};
  }
};

struct Sdp_Comparison
{
  size_t num_files = 0;
  size_t num_different = 0;
  // Files of the second SDP that are hard links
};

// All files, but for the command in control.json and the times in frame.json
Sdp_Comparison compare_bytes(const fs::path &a, const fs::path &b)
{
  const auto files = [](const fs::path &sdp) {
    std::vector<fs::path> result;
    for(const auto &entry : fs::recursive_directory_iterator(sdp))
      if(entry.is_regular_file())
        result.push_back(fs::relative(entry.path(), sdp));
    std::sort(result.begin(), result.end());
    return result;
  };
  const auto text = [](const fs::path &path) {
    const std::regex ignored(
      R"("command": "[^"]*"|"seconds_[a-z]*": *"?[-+.e0-9]*"?)");
    const auto result = read_text(path);
    return path.filename() == "control.json" || path.filename() == "frame.json"
             ? std::regex_replace(result, ignored, "")
             : result;
  };
  CAPTURE(a, b);
  REQUIRE(files(a) == files(b));
  Sdp_Comparison result;
  for(const auto &file : files(a))
    {
      ++result.num_files;
      if(text(a / file) != text(b / file))
        {
          UNSCOPED_INFO("different: " << file);
          ++result.num_different;
        }
    }
  return result;
}

void require_same_bytes(const fs::path &a, const fs::path &b)
{
  const auto comparison = compare_bytes(a, b);
  REQUIRE(comparison.num_different == 0);
  REQUIRE(comparison.num_files > 2);
}

const Args at_encoding_points{{"--encodingPoints", "poleQuadrature"}};

fs::path end_to_end_input(const fs::path &test)
{
  return Test_Config::test_data_dir / "end-to-end_tests" / test / "input";
}
const fs::path scalar_input
  = end_to_end_input("SingletScalar_cT_test_nmax6/primal_dual_optimal");
}

TEST_CASE("pmp2sdp on any number of ranks")
{
  const Converter converter("pmp2sdp/number_of_ranks",
                            {{"--precision", "768"}});
  SECTION("many files")
  {
    const Args args = GENERATE(Args{}, at_encoding_points,
                               Args{{"--encodingPoints", "poleQuadrature"},
                                    {"--workingBasisPrecision", "384"}});
    const auto input = scalar_input / "pmp.nsv";
    require_same_bytes(converter.convert("one", input, 1, args),
                       converter.convert("three", input, 3, args));
  }
  SECTION("a rank that samples another rank's block")
  {
    const auto input = Test_Config::test_data_dir / "pmp2sdp" / "uneven.xml";
    const int num_ranks = 5;
    const auto sdp = converter.convert("five", input, num_ranks,
                                       {{"--verbosity", "debug"}});
    require_same_bytes(converter.convert("one", input, 1), sdp);
    // Only block 1 needs a helper
    int num_helpers = 0;
    for(int rank = 0; rank < num_ranks; ++rank)
      {
        const auto profile = fs::path(sdp.string() + ".profiling")
                             / ("profiling." + std::to_string(rank));
        if(read_text(profile).find("help_block_1") != std::string::npos)
          ++num_helpers;
      }
    REQUIRE(num_helpers == 1);
  }
}

namespace
{
double log2_abs_max(const Parse_Block_Data &block)
{
  Float result = 0;
  for(const auto &x : block.constraint_constants)
    result = std::max(result, El::Abs(x));
  const auto &B = block.constraint_matrix;
  for(int j = 0; j < B.Width(); ++j)
    for(int i = 0; i < B.Height(); ++i)
      result = std::max(result, El::Abs(B.CRef(i, j)));
  REQUIRE(result > Float(0));
  return static_cast<double>(log2(to_Boost_Float(result)));
}

double median_of(std::vector<double> values)
{
  REQUIRE_FALSE(values.empty());
  std::sort(values.begin(), values.end());
  const size_t n = values.size();
  return (values[(n - 1) / 2] + values[n / 2]) / 2;
}
}

// A block with one sample point keeps it, with its rows multiplied by the
// power of 2 that brings them to the median of the other blocks' scales. The
// others are written at other points.
TEST_CASE("pmp2sdp --encodingPoints")
{
  const unsigned int precision = 512, diff_precision = 392;
  struct Input
  {
    std::string name;
    fs::path path;
    size_t num_degree_0, num_encoded;
  };
  const Input input = GENERATE(
    Input{"dfibo",
          end_to_end_input("dfibo-0-0-j=3-c=3.0000-d=3-s=6") / "pmp.xml", 48,
          50},
    Input{"encoding_points",
          Test_Config::test_data_dir / "pmp2sdp" / "encoding_points"
            / "pmp.json",
          1, 3});
  const Converter converter(
    "pmp2sdp/encodingPoints/" + input.name,
    {{"--precision", std::to_string(precision)}, {"--outputFormat", "json"}});
  const auto default_path = converter.convert("default", input.path, 2),
             encoded_path
             = converter.convert("encoded", input.path, 2, at_encoding_points);

  using namespace Test_Util::REQUIRE_Equal;
  const Float_Binary_Precision float_precision(precision, diff_precision);
  const auto sdp = converter.parse("encoded", encoded_path),
             sdp_default = converter.parse("default", default_path);
  DIFF(sdp.control.num_blocks, sdp_default.control.num_blocks);
  DIFF(sdp.objectives.constant, sdp_default.objectives.constant);
  DIFF(sdp.objectives.b, sdp_default.objectives.b);

  std::vector<double> encoded_scales;
  for(int block = 0; block < sdp.control.num_blocks; ++block)
    if(sdp.block_info.at(block).num_points > 1)
      encoded_scales.push_back(log2_abs_max(sdp.block_data.at(block)));
  REQUIRE(encoded_scales.size() == input.num_encoded);
  REQUIRE(sdp.control.num_blocks - encoded_scales.size()
          == input.num_degree_0);
  const double median = median_of(encoded_scales);
  for(int block = 0; block < sdp.control.num_blocks; ++block)
    {
      CAPTURE(block);
      const auto &info = sdp.block_info.at(block);
      const auto &data = sdp.block_data.at(block);
      const auto &data_default = sdp_default.block_data.at(block);
      DIFF(info.dim, sdp_default.block_info.at(block).dim);
      DIFF(info.num_points, sdp_default.block_info.at(block).num_points);
      if(info.num_points > 1)
        {
          REQUIRE(data.constraint_constants
                  != data_default.constraint_constants);
          continue;
        }
      DIFF(data.bilinear_bases_even, data_default.bilinear_bases_even);
      DIFF(data.bilinear_bases_odd, data_default.bilinear_bases_odd);
      REQUIRE(data_default.bilinear_bases_even.Height() == 1);
      const auto basis
        = to_Boost_Float(data_default.bilinear_bases_even.CRef(0, 0));
      const double scale_default = log2_abs_max(data_default)
                                   - 2 * static_cast<double>(log2(abs(basis)));
      const Float factor(to_El_BigFloat(
        pow(Boost_Float(2), std::lround(median - scale_default))));
      auto c = data_default.constraint_constants;
      for(auto &x : c)
        x *= factor;
      auto B = data_default.constraint_matrix;
      B *= factor;
      DIFF(data.constraint_constants, c);
      DIFF(data.constraint_matrix, B);
    }
}

namespace
{
// The functional alpha of the solution y: SDPB's program has a component less,
// the one with the largest |n_i|, which the normalization n.alpha = 1 fixes
Float_Vector
to_functional(const Float_Vector &y, const Float_Vector &normalization)
{
  REQUIRE(normalization.size() == y.size() + 1);
  const auto max = std::max_element(
    normalization.begin(), normalization.end(),
    [](const Float &a, const Float &b) { return El::Abs(a) < El::Abs(b); });
  Float_Vector alpha(y);
  const auto position
    = alpha.insert(alpha.begin() + (max - normalization.begin()), Float(0));
  Float sum = 1;
  for(size_t i = 0; i < alpha.size(); ++i)
    sum -= normalization[i] * alpha[i];
  *position = sum / *max;
  return alpha;
}

Float_Vector
from_functional(Float_Vector alpha, const Float_Vector &normalization)
{
  const auto max = std::max_element(
    normalization.begin(), normalization.end(),
    [](const Float &a, const Float &b) { return El::Abs(a) < El::Abs(b); });
  alpha.erase(alpha.begin() + (max - normalization.begin()));
  return alpha;
}

// c - B y
Float_Vector
constraint_values(const Parse_Block_Data &block, const Float_Vector &y)
{
  auto result = block.constraint_constants;
  const auto &B = block.constraint_matrix;
  REQUIRE(static_cast<size_t>(B.Width()) == y.size());
  for(int n = 0; n < B.Width(); ++n)
    for(int p = 0; p < B.Height(); ++p)
      result.at(p) -= B.CRef(p, n) * y[n];
  return result;
}

struct Basis_Entry
{
  size_t row, column;
  Float value;
};
// frame/basis.txt, see Working_Basis.hxx
std::vector<Basis_Entry> read_basis(const fs::path &path)
{
  std::ifstream is(path);
  std::string word;
  size_t num_columns = 0;
  is >> word >> word >> num_columns >> word;
  std::vector<Basis_Entry> result;
  for(size_t j = 0; j < num_columns; ++j)
    {
      size_t column = 0, num_entries = 0;
      is >> column >> num_entries;
      for(size_t k = 0; k < num_entries; ++k)
        {
          size_t row = 0;
          is >> row >> word;
          const auto p = word.find('p');
          REQUIRE(p != std::string::npos);
          const int exponent = std::stoi(word.substr(p + 1));
          const Float mantissa(word.substr(0, p));
          result.push_back(
            {row, column,
             exponent < 0 ? mantissa >> -exponent : mantissa << exponent});
        }
    }
  REQUIRE(is.good());
  return result;
}
}

// An SDP written in the working basis alpha = T alpha' is the same program: a
// functional has the same objective, and the same values c - B y of the
// constraints, as in the SDP without the working basis.
TEST_CASE("pmp2sdp --workingBasisPrecision")
{
  const unsigned int precision = 768, diff_precision = 500;
  const auto input
    = GENERATE(scalar_input / "pmp.nsv",
               end_to_end_input("1d-isolated-zeros") / "pmp.nsv");
  Args args(at_encoding_points);
  args["--precision"] = std::to_string(precision);
  args["--outputFormat"] = "json";
  const Converter converter("pmp2sdp/workingBasis", args);
  const Args with_working_basis{{"--workingBasisPrecision", "384"}};
  const auto plain_path = converter.convert("plain", input, 2),
             working_path
             = converter.convert("working", input, 2, with_working_basis);

  using namespace Test_Util::REQUIRE_Equal;
  const Float_Binary_Precision float_precision(precision, diff_precision);
  const auto plain = converter.parse("plain", plain_path),
             working = converter.parse("working", working_path);
  REQUIRE(fs::exists(working_path / "frame" / "DONE"));
  const Parse_Normalization_Json original_normalization(
    working_path / "frame" / "normalization.json");
  const auto &n = original_normalization.normalization;
  const auto T = read_basis(working_path / "frame" / "basis.txt");
  // T is not the identity
  REQUIRE(T.size() > n.size());

  Float_Vector working_y;
  for(size_t i = 0; i + 1 < n.size(); ++i)
    working_y.push_back(Float(static_cast<int>(3 * i % 7) - 3) / Float(5));
  const auto working_alpha
    = to_functional(working_y, working.normalization.value().normalization);
  Float_Vector alpha(n.size(), Float(0));
  for(const auto &[row, column, value] : T)
    alpha.at(row) += value * working_alpha.at(column);
  const auto y = from_functional(alpha, n);

  const auto objective = [](const Parse_SDP &sdp, const Float_Vector &y) {
    Float result = sdp.objectives.constant;
    for(size_t i = 0; i < y.size(); ++i)
      result += sdp.objectives.b.at(i) * y[i];
    return result;
  };
  DIFF(objective(working, working_y), objective(plain, y));
  REQUIRE(working.control.num_blocks == plain.control.num_blocks);
  for(int block = 0; block < plain.control.num_blocks; ++block)
    {
      CAPTURE(block);
      const auto &data = plain.block_data.at(block);
      const auto &working_data = working.block_data.at(block);
      DIFF(working_data.bilinear_bases_even, data.bilinear_bases_even);
      auto values = constraint_values(data, y);
      const auto working_values = constraint_values(working_data, working_y);
      // The scale of a block of degree 0 is chosen for each SDP
      if(plain.block_info.at(block).num_points == 1)
        {
          const auto ratio
            = to_Boost_Float(working_values.at(0) / values.at(0));
          const auto factor
            = pow(Boost_Float(2), lround(log2(Boost_Float(abs(ratio)))));
          for(auto &x : values)
            x *= to_El_BigFloat(factor);
        }
      DIFF(working_values, values);
    }

  SECTION("an output path that ends with '/' or '/.'")
  {
    const std::string end = GENERATE("/", "/.");
    const auto output = converter.dir() / "with_slash";
    auto slash_args = with_working_basis;
    slash_args["--output"] = output.string() + end;
    // The second time it replaces the first one's output
    for(int i = 0; i < 2; ++i)
      converter.convert("with_slash_run", input, 2, slash_args);
    require_same_bytes(working_path, output);
  }
  SECTION("--workingBasisFrom")
  {
    Args given{
      {"--encodingPoints", "file"},
      {"--encodingPointsFile", (working_path / "pmp_info.json").string()},
      {"--workingBasisFrom", working_path.string()}};
    const auto given_path = converter.convert("given", input, 2, given);
    REQUIRE(read_text(given_path / "frame" / "basis.txt")
            == read_text(working_path / "frame" / "basis.txt"));
    // The points are read from a file with the digits of the SDP's precision
    for(int block = 0; block < plain.control.num_blocks; ++block)
      {
        CAPTURE(block);
        const auto name = "block_data_" + std::to_string(block);
        const Parse_Block_Data a(given_path / name), b(working_path / name);
        DIFF(a.bilinear_bases_even, b.bilinear_bases_even);
        DIFF(a.constraint_constants, b.constraint_constants);
        DIFF(a.constraint_matrix, b.constraint_matrix);
      }
  }
  SECTION("control.json lists the blocks with startMeasureFactors")
  {
    // Without an objective, the scalings are changed for SDPB's start
    const auto data = Test_Config::test_data_dir / "pmp2sdp" / "reuse_sdp";
    const auto no_objective = converter.dir() / "no_objective";
    fs::copy(data, no_objective);
    write_text(no_objective / "point_a.json",
               std::regex_replace(read_text(data / "point_a.json"),
                                  std::regex("\"objective\": \\[[^\\]]*\\]"),
                                  "\"objective\": [\"0\", \"0\", \"0\"]"));
    write_file_list(no_objective / "pmp.nsv",
                    {"point_a.json", "continuum.json"});
    const auto feasibility_path = converter.convert(
      "feasibility", no_objective / "pmp.nsv", 2, with_working_basis);

    const auto listed = [](const fs::path &sdp) {
      const auto control = read_text(sdp / "control.json");
      std::smatch match;
      REQUIRE(std::regex_search(
        control, match,
        std::regex("\"start_measure_blocks\": \\[([0-9, ]*)\\]")));
      return match[1].str();
    };
    const auto have_factors = [](const fs::path &sdp) {
      const auto info = read_text(sdp / "pmp_info.json");
      const std::regex index_or_factors(
        "\"index\":\"?([0-9]+)|\"startMeasureFactors\"");
      std::string index, result;
      for(std::sregex_iterator it(info.begin(), info.end(), index_or_factors),
          end;
          it != end; ++it)
        if((*it)[1].matched)
          index = (*it)[1].str();
        else
          result += (result.empty() ? "" : ", ") + index;
      return result;
    };
    REQUIRE(listed(working_path) == have_factors(working_path));
    REQUIRE(listed(feasibility_path) == have_factors(feasibility_path));
    REQUIRE(!listed(feasibility_path).empty());
    auto measure = with_working_basis;
    const auto at = [&](const std::string &a) {
      measure["--startMeasureExponent"] = a;
      return converter.convert("exponent_" + a, no_objective / "pmp.nsv", 2,
                               measure);
    };
    require_same_bytes(feasibility_path, at("0.5"));
    REQUIRE(listed(at("0")).empty());
    const auto quarter = at("0.25");
    REQUIRE(!listed(quarter).empty());
    REQUIRE(read_text(quarter / "pmp_info.json")
            != read_text(feasibility_path / "pmp_info.json"));
    measure["--startMeasureExponent"] = "1.01";
    converter.refuse("bad_exponent", input, "must be from 0 to 1", measure);
    measure["--startMeasureExponent"] = "1";
    measure["--encodingPoints"] = "samplePoints";
    converter.refuse("bad_points", input, "needs --encodingPoints", measure);
    converter.refuse("missing_basis", input, "needs --workingBasisPrecision",
                     {{"--startMeasureExponent", "0.5"}});
    converter.refuse("given_measure", input, "does not combine",
                     {{"--startMeasureExponent", "0.25"},
                      {"--workingBasisFrom", working_path.string()}});
    REQUIRE(read_text(plain_path / "control.json").find("start_measure_blocks")
            == std::string::npos);
  }
  SECTION("refused")
  {
    converter.refuse("basis_from_plain", input, "frame",
                     {{"--workingBasisFrom", plain_path.string()}});
  }
}

TEST_CASE("pmp2sdp --pmpPrecision for the objective and normalization in a "
          "working basis")
{
  const Converter converter("pmp2sdp/precision_vectors",
                            {{"--precision", "384"}});
  const auto basis_directory = converter.dir() / "given" / "frame";
  fs::create_directories(basis_directory);
  write_text(basis_directory / "DONE", "\n");
  write_text(basis_directory / "frame.json", R"({"Q_precision":384})");
  write_text(basis_directory / "basis.txt",
             "functional_basis 2\n2 1\n0 1 0 1p0\n1 2 0 -1p0 1 1p0\n");
  // T^t (1, 1 + 2^-100) = (1, 2^-100). The polynomial vector
  // (1, 1+x) becomes (1, x), without a loss in its largest coefficient.
  const std::string close
    = R"(["1","1.0000000000000000000000000000007888609052210118054117285652827862296732064351090230047702789306640625"])";
  const std::string unit = R"(["0","1"])";
  const bool objective = GENERATE(false, true);
  CAPTURE(objective);
  const auto input = converter.dir() / "vectors.json";
  write_text(
    input, R"({"objective":)" + (objective ? close : unit)
             + R"(,"normalization":)" + (objective ? unit : close)
             + R"(,"PositiveMatrixWithPrefactorArray":[{)"
               R"("DampedRational":{"base":"0.5","constant":"1","poles":[]},)"
               R"("polynomials":[[[["1"],["1","1"]]]]}]})");
  Args args{{"--pmpPrecision", "404"},
            {"--workingBasisFrom", basis_directory.parent_path().string()}};
  const auto vector = objective ? "objective" : "normalization";
  // Even with a large neighbour the tiny component costs over 100 bits.
  converter.refuse("small_component", input, vector, args);
  // Now both entries are small: (2^-100, -2^-100). The polynomial
  // vector becomes (x, -2^-100), without cancellation of coefficients.
  write_text(basis_directory / "basis.txt",
             "functional_basis 2\n2 1\n0 2 0 -1p0 1 1p0\n1 1 0 -1p-100\n");
  converter.refuse("too_few", input, vector, args);
  // (2 + 2^-100) / 2^-100 exceeds 2^101 by one.
  args["--pmpPrecision"] = "485";
  converter.refuse("boundary", input, vector, args);
  args["--pmpPrecision"] = "486";
  converter.convert("enough", input, 2, args);
  // One decimal digit of expected loss needs seven digits in the Gram
  // matrix. The first whole number of bits that supplies them is 24.
  write_text(basis_directory / "frame.json", R"({"Q_precision":23})");
  converter.refuse("short_gram", input, "needs at least 24 bits", args);
  write_text(basis_directory / "frame.json", R"({"Q_precision":24})");
  converter.convert("enough_gram", input, 2, args);
  // A negative loss cannot lower the five-digit minimum.
  write_text(basis_directory / "basis.txt",
             "functional_basis 2\n2 -3\n0 2 0 -1p0 1 1p0\n1 1 0 -1p-100\n");
  write_text(basis_directory / "frame.json", R"({"Q_precision":16})");
  converter.refuse("negative_loss", input, "needs at least 17 bits", args);
  write_text(basis_directory / "frame.json", R"({"Q_precision":17})");
  converter.convert("floor_gram", input, 2, args);
  // Even without a declared input precision, losing 100 bits of 128
  // leaves fewer than the 32 guard bits required for the conversion.
  args.erase("--pmpPrecision");
  args["--workingBasisExtraPrecision"] = "128";
  converter.refuse("guard_bits", input, "guard bits", args);
}

TEST_CASE("pmp2sdp --pmpPrecision")
{
  const auto data = Test_Config::test_data_dir / "pmp2sdp";
  const Converter converter("pmp2sdp/precision", {{"--precision", "384"}});
  Args args(at_encoding_points);
  const auto working = data / "reuse_sdp";
  const auto input = converter.dir() / "input";
  fs::copy(working, input);
  const auto list = input / "pmp.nsv";
  write_file_list(list, {"point_a.json", "continuum.json"});
  converter.refuse("below", list, "is lower than --precision",
                   {{"--pmpPrecision", "383"}});
  args["--pmpPrecision"] = "768";
  args["--workingBasisPrecision"] = "384";
  converter.convert("more_basis", list, 2, args);
  args["--pmpPrecision"] = "384";
  converter.refuse("frame", list, "the change of basis", args);

  // With n = (1, 1/4, 1/8), eliminate the first component.
  // 1/4 - (1 - 2^-20)/4 loses exactly 20 bits.
  const bool objective = GENERATE(false, true);
  CAPTURE(objective);
  const auto point = input / "point_a.json";
  const std::string first = "0.99999904632568359375";
  const std::string zero = "0";
  write_text(
    point, R"({"normalization":["1","0.25","0.125"],"objective":[")"
             + (objective ? first : zero)
             + R"(","0.25","0"],"PositiveMatrixWithPrefactorArray":[{)"
               R"("DampedRational":{"base":"0.5","constant":"1","poles":[]},)"
               R"("polynomials":[[[[")"
             + (objective ? zero : first) + R"("],["0.25"],["0"]]]]}]})");
  converter.refuse("too_few", point,
                   objective ? "normalizing the objective"
                             : "normalizing block",
                   {{"--pmpPrecision", "403"}});
  converter.convert("enough", point, 2, {{"--pmpPrecision", "404"}});
}
}
