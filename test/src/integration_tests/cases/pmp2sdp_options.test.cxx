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
  size_t num_linked = 0;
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
      if(fs::hard_link_count(b / file) > 1)
        ++result.num_linked;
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

// An SDP that takes the blocks of unchanged inputs from another SDP must be
// the one that is converted from all inputs, with those blocks linked.
TEST_CASE("pmp2sdp --reuseSdp")
{
  SECTION("inputs in another order, three of them new")
  {
    // At 512 bits the normalization, given with 233 digits, is not written as
    // it was read
    const Converter converter("pmp2sdp/reuseSdp/new_paths",
                              {{"--precision", "512"}});
    const auto input = converter.dir() / "input";
    fs::copy(scalar_input, input, fs::copy_options::recursive);
    std::vector<fs::path> files;
    {
      std::ifstream is(input / "pmp.nsv", std::ios::binary);
      for(std::string file; std::getline(is, file, '\0');)
        if(!file.empty())
          files.emplace_back(file);
    }
    REQUIRE(files.size() > 4);
    const auto old_input = input / "pmp.nsv";
    const auto replacements = input / "replacements.nsv";
    for(size_t i = 0; i < 3; ++i)
      {
        const fs::path renamed
          = files[i].parent_path() / ("new_" + files[i].filename().string());
        fs::copy_file(input / files[i], input / renamed);
        files[i] = renamed;
      }
    write_file_list(replacements, {files[0], files[1], files[2]});
    // Points from a file go by the index of the block
    const bool points_from_file = GENERATE(false, true);
    if(!points_from_file)
      std::reverse(files.begin(), files.end());
    const auto new_input = input / "pmp_new.nsv";
    write_file_list(new_input, files);
    Args args;
    if(points_from_file)
      {
        const auto points = converter.convert("points", old_input, 2);
        args = {{"--encodingPoints", "file"},
                {"--encodingPointsFile", (points / "pmp_info.json").string()}};
      }
    CAPTURE(points_from_file);
    const auto old_sdp = converter.convert("old", old_input, 4, args),
               full = converter.convert("full", new_input, 4, args);
    args["--reuseSdp"] = old_sdp.string();
    args["--replaceInput"] = replacements.string();
    const auto reused
      = converter.convert("reused", new_input, points_from_file ? 1 : 2, args);
    require_same_bytes(full, reused);
    REQUIRE(compare_bytes(full, reused).num_linked > 0);

    if(points_from_file)
      {
        // Each block gets the points that the file has for another one
        auto moved_files = files;
        std::reverse(moved_files.begin(), moved_files.end());
        const auto moved_input = input / "pmp_moved.nsv";
        write_file_list(moved_input, moved_files);
        converter.refuse("refused_moved", moved_input,
                         "written at other points", args);

        // A point of the last block, which is reused, differs in its 25th
        // digit
        const fs::path points = args.at("--encodingPointsFile");
        const auto original = read_text(points);
        auto changed = original;
        const std::regex first_digits(R"("samplePoints":\["[0-9.]{26})");
        size_t end = 0;
        for(std::sregex_iterator
              it(original.begin(), original.end(), first_digits),
            none;
            it != none; ++it)
          end = it->position() + it->length();
        REQUIRE(end > 0);
        auto &digit = changed.at(end - 1);
        digit = digit == '9' ? '8' : static_cast<char>(digit + 1);
        write_text(points, changed);
        converter.refuse("refused_other_digit", new_input,
                         "written at other points", args);
        write_text(points, original);
      }

    auto refused_args = args;
    refused_args["--precision"] = "640";
    converter.refuse("refused_precision", new_input,
                     "written with another --precision", refused_args);
    // Another first digit in the normalization
    const auto normalization_file
      = std::find_if(files.begin(), files.end(), [&](const fs::path &file) {
          return read_text(input / file).find("normalization")
                 != std::string::npos;
        });
    REQUIRE(normalization_file != files.end());
    auto text = read_text(input / *normalization_file);
    auto &digit
      = text.at(text.find_first_of("123456789", text.find("normalization")));
    digit = digit == '9' ? '8' : static_cast<char>(digit + 1);
    write_text(input / *normalization_file, text);
    converter.refuse("refused_normalization", new_input,
                     "the normalization differs", args);
  }

  SECTION("the reused input has the objective too")
  {
    const Converter converter("pmp2sdp/reuseSdp/objective",
                              {{"--precision", "512"}});
    const auto data = Test_Config::test_data_dir / "pmp2sdp" / "reuse_sdp";
    const auto input = converter.dir() / "input";
    fs::copy(data, input, fs::copy_options::recursive);
    const auto old_input = input / "old.nsv", new_input = input / "new.nsv";
    fs::copy_file(input / "continuum.json", input / "continuum_new.json");
    write_file_list(old_input, {"point_a.json", "continuum.json"});
    write_file_list(new_input, {"point_a.json", "continuum_new.json"});
    const auto old_sdp = converter.convert("old", old_input, 2),
               full = converter.convert("full", new_input, 2);
    const Args args{
      {"--reuseSdp", old_sdp.string()},
      {"--replaceInput", (input / "continuum_new.json").string()}};
    converter.refuse("missing_list", new_input, "must be given together",
                     {{"--reuseSdp", old_sdp.string()}});
    converter.refuse("missing_file", new_input, "has no blocks in",
                     {{"--reuseSdp", old_sdp.string()},
                      {"--replaceInput", (input / "point_a.json").string()}});
    for(const int num_procs : {1, 3})
      {
        CAPTURE(num_procs);
        const auto reused = converter.convert(
          "reused_" + std::to_string(num_procs), new_input, num_procs, args);
        require_same_bytes(full, reused);
        REQUIRE(compare_bytes(full, reused).num_linked > 0);
      }
    // The path is the old one, and the file has three matrices, not one. It
    // is read, since no other file has the objective.
    write_text(input / "point_a.json",
               std::regex_replace(
                 read_text(input / "continuum.json"), std::regex("^\\{"),
                 R"({"objective": ["0", "1", "-0.5"],)"
                 R"( "normalization": ["1", "0.25", "0.125"],)",
                 std::regex_constants::format_first_only));
    converter.refuse("refused_matrices", new_input,
                     "The number of blocks has changed", args);
  }

  SECTION("the output must not overwrite an input")
  {
    const Converter converter("pmp2sdp/reuseSdp/overwrite",
                              {{"--precision", "512"}});
    const auto data = Test_Config::test_data_dir / "pmp2sdp" / "reuse_sdp";
    const auto input = converter.dir() / "input";
    fs::copy(data, input, fs::copy_options::recursive);
    const auto list = input / "pmp.nsv";
    write_file_list(list, {"point_a.json", "continuum.json"});
    // new_temp is where the SDP "new" is written first
    const auto old_sdp = converter.convert("new_temp", list, 2);
    const auto message = "would overwrite an input";
    Args args{{"--reuseSdp", old_sdp.string()},
              {"--replaceInput", (input / "point_a.json").string()}};
    converter.refuse("new", list, message, args);
    args["--output"] = old_sdp.string();
    converter.refuse("onto_the_old_sdp", list, message, args);
    for(const auto &dir : {"nested", "nested_temp"})
      {
        const auto output = converter.dir() / dir;
        fs::create_directories(output);
        // An SDP that may be replaced, but for the list in it
        write_text(output / "control.json", "old");
        const auto inner = output / "changed.nsv", outer = input / "outer.nsv";
        write_file_list(inner, {fs::absolute(input / "point_a.json")});
        write_file_list(outer, {fs::absolute(inner)});
        // Each test runner clears its own directory at startup. Give the
        // converter a separate output path so only it can remove the list.
        const auto target = (converter.dir() / "nested").string();
        converter.refuse("nested_input", outer, message,
                         {{"--output", target}});
        for(const auto &path : {inner, outer})
          converter.refuse("nested_replacement", list, message,
                           {{"--output", target},
                            {"--reuseSdp", old_sdp.string()},
                            {"--replaceInput", path.string()}});
        REQUIRE(fs::exists(inner));
      }
    converter.refuse("onto_the_input", list, message,
                     {{"--output", input.string()}});
    // working.frame-work holds the basis of the SDP "working"
    const auto temporary_directory = converter.dir() / "working.frame-work";
    fs::copy(input, temporary_directory, fs::copy_options::recursive);
    converter.refuse("working", temporary_directory / "pmp.nsv", message,
                     {{"--workingBasisPrecision", "384"}});
    const auto old_sdp_in_basis = converter.convert(
      "kept_temp", list, 2, {{"--workingBasisPrecision", "384"}});
    // It would be replaced by the output, or by its temporary directory
    for(const auto &output : {"kept_temp", "kept"})
      converter.refuse("replaced_basis", list, message,
                       {{"--output", (converter.dir() / output).string()},
                        {"--workingBasisFrom", old_sdp_in_basis.string()}});
    REQUIRE(fs::exists(old_sdp_in_basis / "frame" / "DONE"));
    // Files other than the sources
    const auto points_file = old_sdp / "pmp_info.json";
    converter.refuse("new", list, message,
                     {{"--encodingPoints", "file"},
                      {"--encodingPointsFile", points_file.string()}});
    const auto list_in_output = old_sdp / "list.nsv";
    write_file_list(list_in_output, {input / "point_a.json"});
    converter.refuse("new", list_in_output, message);
    REQUIRE(fs::exists(points_file));
    REQUIRE(fs::exists(list_in_output));
    REQUIRE(fs::exists(temporary_directory / "point_a.json"));
    REQUIRE(fs::exists(old_sdp / "control.json"));
    REQUIRE(fs::exists(input / "point_a.json"));
  }

  SECTION("which component is eliminated, and SDPs of other versions")
  {
    Args common_args(at_encoding_points);
    common_args["--precision"] = "512";
    const Converter converter("pmp2sdp/reuseSdp/eliminated", common_args);
    const auto data = Test_Config::test_data_dir / "pmp2sdp" / "reuse_sdp";
    const auto input = converter.dir() / "input";
    fs::copy(data, input, fs::copy_options::recursive);
    // point_a.json with another last component of the normalization
    const auto list_with_last_component = [&](const std::string &name,
                                              const std::string &value) {
      auto text = read_text(data / "point_a.json");
      const std::string old_value = "\"0.125\"";
      const auto position = text.find(old_value, text.find("normalization"));
      REQUIRE(position != std::string::npos);
      text.replace(position, old_value.size(), '"' + value + '"');
      write_text(input / (name + ".json"), text);
      write_file_list(input / (name + ".nsv"),
                      {"continuum.json", name + ".json"});
      return input / (name + ".nsv");
    };
    const std::regex eliminated_regex(",\\s*\"eliminated\":\\s*([0-9]+)");
    const auto eliminated = [&](const fs::path &sdp, const char *file) {
      const auto text = read_text(sdp / file);
      std::smatch match;
      REQUIRE(std::regex_search(text, match, eliminated_regex));
      return std::stoi(match[1]);
    };
    const auto change = [](const fs::path &path, const std::regex &regex,
                           const std::string &replacement) {
      const auto text = read_text(path);
      REQUIRE(std::regex_search(text, regex));
      write_text(path, std::regex_replace(text, regex, replacement));
    };
    // The largest component is the last one, by 1e-200. That is seen at the
    // precision of the conversion, but not in the 512 bits that are written.
    const auto last
      = list_with_last_component("last", "1." + std::string(199, '0') + "1"),
      first = list_with_last_component("first", "1");
    const auto last_sdp = converter.convert("last_sdp", last, 2),
               first_sdp = converter.convert("first_sdp", first, 2);
    // control.json has it for SDPB, which compares it with that of a state
    for(const auto &file : {"normalization.json", "control.json"})
      {
        CAPTURE(file);
        REQUIRE(eliminated(last_sdp, file) == 2);
        REQUIRE(eliminated(first_sdp, file) == 0);
      }
    REQUIRE(std::regex_replace(read_text(last_sdp / "normalization.json"),
                               eliminated_regex, "")
            == std::regex_replace(read_text(first_sdp / "normalization.json"),
                                  eliminated_regex, ""));
    // The blocks of continuum.json were divided by the last component
    converter.refuse("refused_eliminated", first, "the normalization differs",
                     {{"--reuseSdp", last_sdp.string()},
                      {"--replaceInput", (input / "first.json").string()}});
    // An SDP of an older version has no record of the problem
    const auto a = input / "a.nsv", b = input / "b.nsv";
    write_file_list(a, {"continuum.json", "point_a.json"});
    write_file_list(b, {"continuum.json", "point_b.json"});
    const auto old_sdp = converter.convert("old", a, 2);
    const auto older_sdp = converter.dir() / "older_sdp";
    fs::copy(old_sdp, older_sdp, fs::copy_options::recursive);
    change(older_sdp / "control.json", std::regex("\"problem\""), "\"other\"");
    converter.refuse("refused_older", b, "write that SDP again",
                     {{"--reuseSdp", older_sdp.string()},
                      {"--replaceInput", (input / "point_b.json").string()}});
    // A setting that this version doesn't have may change the program
    change(old_sdp / "control.json", std::regex("\"max_num_poles\""),
           "\"eliminate_isolated_row\": 1, \"max_num_poles\"");
    converter.refuse("refused_unknown_setting", b, "not one of this pmp2sdp",
                     {{"--reuseSdp", old_sdp.string()},
                      {"--replaceInput", (input / "point_b.json").string()}});
  }

  // The scale of the blocks of degree 0 depends on all others, also on those
  // that are not converted again
  SECTION("at encoding points")
  {
    Args common_args(at_encoding_points);
    common_args["--precision"] = "512";
    const Converter converter("pmp2sdp/reuseSdp/encoding_points", common_args);
    const auto data = Test_Config::test_data_dir / "pmp2sdp" / "reuse_sdp";
    const auto input = converter.dir() / "input";
    fs::copy(data, input, fs::copy_options::recursive);
    const auto a = input / "a.nsv", b = input / "b.nsv",
               scaled = input / "scaled.nsv";
    write_file_list(a, {"continuum.json", "point_a.json"});
    write_file_list(b, {"continuum.json", "point_b.json"});
    write_file_list(scaled, {"continuum_scaled.json", "point_a.json"});
    const auto old_sdp = converter.convert("old", a, 2),
               full = converter.convert("full", b, 2);
    // Otherwise nothing depends on the scale
    REQUIRE(compare_bytes(full, converter.convert("full_scaled", scaled, 2))
              .num_different
            > 0);
    for(const int num_procs : {1, 3})
      {
        CAPTURE(num_procs);
        const auto reused = converter.convert(
          "reused_" + std::to_string(num_procs), b, num_procs,
          {{"--reuseSdp", old_sdp.string()},
           {"--replaceInput", (input / "point_b.json").string()}});
        require_same_bytes(full, reused);
        REQUIRE(compare_bytes(full, reused).num_linked > 0);
      }
    // Rewriting the same path must replace the data, even on one rank.
    fs::copy_file(input / "point_b.json", input / "point_a.json",
                  fs::copy_options::overwrite_existing);
    const auto overwrite = converter.convert(
      "overwrite", a, 1,
      {{"--reuseSdp", old_sdp.string()},
       {"--replaceInput", (input / "point_a.json").string()}});
    const auto rewritten = converter.convert("rewritten", a, 2);
    REQUIRE(compare_bytes(old_sdp, rewritten).num_different > 0);
    require_same_bytes(rewritten, overwrite);
    REQUIRE(compare_bytes(rewritten, overwrite).num_linked > 0);
    fs::copy_file(data / "point_a.json", input / "point_a.json",
                  fs::copy_options::overwrite_existing);
    // point_a.json's block has the scale that the old continuum gave it
    converter.refuse(
      "refused_scale", scaled, "its scale would differ",
      {{"--reuseSdp", old_sdp.string()},
       {"--replaceInput", (input / "continuum_scaled.json").string()}});
    const auto other_precision = converter.convert(
      "old_448", a, 2, {{"--encodingExtraPrecision", "448"}});
    converter.refuse("refused_extra_precision", b,
                     "written with another --encodingExtraPrecision",
                     {{"--reuseSdp", other_precision.string()},
                      {"--replaceInput", (input / "point_b.json").string()}});
    // An SDP that doesn't record its scale or its settings, or has another
    // name for a part of the scale
    for(const std::string member :
        {"encoding_scale", "encoded", "settings", "normalization_hash"})
      {
        const auto unrecorded = converter.dir() / ("without_" + member);
        fs::copy(old_sdp, unrecorded, fs::copy_options::recursive);
        auto control = read_text(unrecorded / "control.json");
        const auto name = control.find('"' + member + '"');
        REQUIRE(name != std::string::npos);
        control.replace(name + 1, 3, "old");
        write_text(unrecorded / "control.json", control);
        converter.refuse(
          "refused_without_" + member, b, "write that SDP again",
          {{"--reuseSdp", unrecorded.string()},
           {"--replaceInput", (input / "point_b.json").string()}});
      }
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
    converter.refuse("other_basis", input, "--workingBasisFrom must be",
                     {{"--reuseSdp", working_path.string()},
                      {"--workingBasisFrom", plain_path.string()},
                      {"--replaceInput", input.string()}});
  }
}

TEST_CASE("pmp2sdp --reuseSdp in a working basis")
{
  const bool feasibility = GENERATE(false, true);
  CAPTURE(feasibility);
  Args args(at_encoding_points);
  args["--precision"] = "384";
  const Converter converter("pmp2sdp/reuseSdp/workingBasis", args);
  const auto input = converter.dir() / "input";
  fs::copy(Test_Config::test_data_dir / "pmp2sdp" / "reuse_sdp", input,
           fs::copy_options::recursive);
  if(feasibility)
    for(const auto &name : {"point_a.json", "point_b.json"})
      {
        const auto path = input / name;
        write_text(path,
                   std::regex_replace(read_text(path),
                                      std::regex(R"("objective": \[[^\]]*\])"),
                                      R"("objective": ["0","0","0"])"));
      }
  const auto a = input / "a.nsv", b = input / "b.nsv";
  write_file_list(a, {"point_a.json", "continuum.json"});
  write_file_list(b, {"point_b.json", "continuum.json"});
  auto donor = converter.convert("old", a, 2,
                                 {{"--workingBasisPrecision", "384"},
                                  {"--encodingPoints", "poleQuadrature"}});
  // The first block is a single constant constraint. With a working basis
  // its own contribution to Q has one nonzero eigenvalue, ||B||^2 / b^4,
  // where b is its bilinear basis entry. Scaling by the nearest power of
  // two puts that eigenvalue between 1/2 and 2.
  const Float_Binary_Precision float_precision(384, 384);
  const auto first = Parse_Block_Data(donor / "block_data_0");
  const auto &B = first.constraint_matrix;
  REQUIRE(B.Height() == 1);
  const auto &basis = first.bilinear_bases_even.CRef(0, 0);
  Float norm2 = 0;
  for(int j = 0; j < B.Width(); ++j)
    norm2 += B.CRef(0, j) * B.CRef(0, j);
  const Float eigenvalue = norm2 / (basis * basis * basis * basis);
  REQUIRE(eigenvalue >= Float(0.5));
  REQUIRE(eigenvalue <= Float(2));
  REQUIRE((read_text(donor / "pmp_info.json").find("startMeasureFactors")
           != std::string::npos)
          == feasibility);
  for(const bool back : {false, true})
    {
      const auto suffix = back ? "_a" : "_b";
      const auto list = back ? a : b;
      const auto changed = input / (back ? "point_a.json" : "point_b.json");
      const auto full
        = converter.convert(std::string("full") + suffix, list, 2,
                            {{"--workingBasisFrom", donor.string()}});
      const auto updated
        = converter.convert(std::string("updated") + suffix, list, 3,
                            {{"--reuseSdp", donor.string()},
                             {"--replaceInput", changed.string()}});
      require_same_bytes(full, updated);
      REQUIRE(compare_bytes(full, updated).num_linked == 6);
      donor = updated;
    }
  const auto frame = donor / "frame" / "frame.json";
  write_text(frame, std::regex_replace(
                      read_text(frame),
                      std::regex("checked_each_component_at_each_point"),
                      "old_check"));
  converter.refuse("unchecked", b, "check cancellation at each point",
                   {{"--reuseSdp", donor.string()},
                    {"--replaceInput", (input / "point_b.json").string()}});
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
  args["--pmpPrecision"] = "384";
  // A trivial normalization isolates the loss from interpolation.
  const auto sampled = converter.dir() / "samples.json";
  const auto coefficients = converter.dir() / "coefficients.json";
  const auto trivial = [](const fs::path &file) {
    return std::regex_replace(read_text(file),
                              std::regex(R"("normalization": \[[^\]]*\])"),
                              R"("normalization":["1","0","0"])");
  };
  write_text(sampled, trivial(data / "sampled" / "sampled.json"));
  write_text(coefficients, trivial(data / "sampled" / "polynomials.json"));
  converter.convert("coefficients", coefficients, 2, args);
  const auto working = data / "reuse_sdp";
  const auto input = converter.dir() / "input";
  fs::copy(working, input);
  const auto list = input / "pmp.nsv";
  write_file_list(list, {"point_a.json", "continuum.json"});
  converter.refuse("below", sampled, "is lower than --precision",
                   {{"--pmpPrecision", "383"}});
  converter.refuse("samples", sampled, "the step to the encoding points",
                   args);
  args["--pmpPrecision"] = "768";
  converter.convert("more_samples", sampled, 2, args);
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

TEST_CASE("pmp2sdp --pmpPrecision for sampledValues in a working basis")
{
  const Converter converter("pmp2sdp/precision_samples",
                            {{"--precision", "384"}});
  const auto frame = converter.dir() / "given" / "frame";
  fs::create_directories(frame);
  write_text(frame / "DONE", "\n");
  write_text(frame / "frame.json", R"({"Q_precision":384})");
  write_text(frame / "basis.txt",
             "functional_basis 2\n2 0\n0 1 0 1p0\n1 2 0 -1p0 1 1p0\n");
  // Subtracting the first component from the second leaves samples
  // (0, -2^-19). The first is ambiguous, the second costs nearly 21 bits.
  const auto input = converter.dir() / "samples.json";
  write_text(input, R"({"objective":["0","1"],"normalization":["1","0"],
    "PositiveMatrixWithPrefactorArray":[{
      "prefactor":{"base":"0.5","constant":"1","poles":[]},
      "samplePoints":["1","2"],"sampleScalings":["1","1"],
      "sampledValues":[[[["1","2"],["1","1.9999980926513671875"]]]]}]})");
  Args args{{"--workingBasisFrom", frame.parent_path().string()},
            {"--pmpPrecision", "403"}};
  converter.refuse("zero", input, "sample point 0", args);
  auto data = read_text(input);
  data.replace(data.find(R"("1","1.999998)"), 3, R"("1.5")");
  write_text(input, data);
  args["--pmpPrecision"] = "404";
  converter.refuse("too_few", input, "sample point 1", args);
  args["--pmpPrecision"] = "405";
  converter.convert("enough", input, 1, args);
}

TEST_CASE(
  "pmp2sdp: a reused CBOR header must agree with the saved block count")
{
  const Converter converter("pmp2sdp/reused_cbor", {{"--precision", "512"}});
  const auto parts
    = fs::absolute(Test_Config::test_data_dir / "pmp2sdp" / "cbor");
  const auto objective = parts / "objective.cbor";
  const auto matrices = converter.dir() / "matrices.cbor";
  const auto list = converter.dir() / "parts.nsv";
  write_file_list(list, {objective, matrices});
  write_text(matrices, read_text(parts / "sampled.cbor"));
  const auto donor = converter.convert("once", list, 1);
  const Args reuse{{"--reuseSdp", donor.string()},
                   {"--replaceInput", objective.string()}};
  converter.convert("unchanged", list, 1, reuse);
  write_text(matrices, read_text(parts / "constraint.cbor"));
  converter.refuse("changed", list, "The number of blocks has changed", reuse);
}

TEST_CASE("pmp2sdp: a bad last CBOR part leaves the previous SDP intact")
{
  const Converter converter("pmp2sdp/late_input", {{"--precision", "512"}});
  const auto parts
    = fs::absolute(Test_Config::test_data_dir / "pmp2sdp" / "cbor");
  const auto output = converter.dir() / "previous";
  fs::create_directories(output);
  write_text(output / "control.json", "previous");
  const auto bad = converter.dir() / "bad.cbor";
  write_text(bad, read_text(parts / "sampled.cbor") + "trailing");
  const auto list = converter.dir() / "parts.nsv";
  write_file_list(list,
                  {parts / "objective.cbor", parts / "normalization.cbor",
                   parts / "sampled.cbor", bad});
  const Test_Case_Runner runner("pmp2sdp/late_input_failure");
  runner.mpi_run({Test_Config::program("pmp2sdp"),
                  {{"--precision", "512"},
                   {"--input", list.string()},
                   {"--output", output.string()}}},
                 1, 1, "Trailing data after CBOR part");
  // The previous reader failed before even converting the first matrix.
  REQUIRE(fs::file_size(converter.dir() / "previous_temp" / "block_data_0.bin")
          > 0);
  REQUIRE(read_text(output / "control.json") == "previous");
  write_text(bad, read_text(parts / "sampled.cbor"));
  converter.convert("retry", list, 1, {{"--output", output.string()}});
  REQUIRE(fs::file_size(output / "block_data_1.bin") > 0);
  REQUIRE(read_text(output / "control.json") != "previous");
}

TEST_CASE("pmp2sdp: sampledValues from CBOR with a polynomial on another rank")
{
  const Converter converter("pmp2sdp/mixed_cbor",
                            {{"--precision", "512"},
                             {"--outputFormat", "json"},
                             {"--workingBasisPrecision", "512"},
                             {"--encodingPoints", "poleQuadrature"}});
  const auto first = converter.dir() / "first.json";
  const auto interval = converter.dir() / "interval.json";
  const auto binary = fs::absolute(Test_Config::test_data_dir / "pmp2sdp"
                                   / "cbor" / "sampled.cbor");
  write_text(first, R"({"objective":["0","1"],"normalization":["1","0"],
    "PositiveMatrixWithPrefactorArray":[{
      "prefactor":{"base":"0.5","constant":"1","poles":[]},
      "polynomials":[[[["2","1"],["-1"]]]]}]})");
  // The Haskell file gives 1+x and 1 by their values at both endpoints.
  write_text(interval, R"({"PositiveMatrixWithPrefactorArray":[{
    "label":"gap","domain":{"interval":["0.0","1.0"]},
    "samplePoints":["0.0","1.0"],"polynomials":[[[["1","1"],["1"]]]]}]})");
  const auto mixed = converter.dir() / "mixed.nsv";
  const auto reference = converter.dir() / "polynomials.nsv";
  write_file_list(mixed, {first.filename(), binary});
  write_file_list(reference, {first.filename(), interval.filename()});
  const auto actual = converter.convert("mixed", mixed, 2);
  const auto expected = converter.convert("polynomials", reference, 2);
  REQUIRE(read_text(actual / "frame" / "basis.txt")
          == read_text(expected / "frame" / "basis.txt"));
  converter.require_close(actual, expected, 512, 392);

  // Same exact integers, but the part now promises at most 511 bits.
  auto bytes = read_text(binary);
  const auto offset = bytes.find("precision");
  REQUIRE(offset != std::string::npos);
  REQUIRE(bytes.substr(offset + 9, 3) == std::string("\x19\x03\x00", 3));
  bytes.replace(offset + 9, 3, "\x19\x01\xff", 3);
  const auto short_part = converter.dir() / "short.cbor";
  write_text(short_part, bytes);
  write_file_list(mixed, {first.filename(), short_part.filename()});
  converter.refuse("too_short", mixed, "writer precision of 511 bits");
}

// test/data/pmp2sdp/sampled: the same program, once by its polynomials and
// once by their exact values at the sample points
TEST_CASE(
  "pmp2sdp: half-line samples need distinct points and matching weights")
{
  const Converter converter("pmp2sdp/sampled-grid", {{"--precision", "256"}});
  const auto input = converter.dir() / "input.json";
  const auto write = [&](const std::string &grid) {
    write_text(
      input, R"({"objective":["0","1"],"normalization":["1","0"],
      "PositiveMatrixWithPrefactorArray":[{
      "prefactor":{"constant":"1","base":"0.5","poles":[]},)"
               + grid + R"(,"sampledValues":[[[["4","7"],["-1","-1"]]]]}]})");
  };
  write(R"("samplePoints":["1","1"],"sampleScalings":["1","1"])");
  converter.refuse("duplicate", input, "samplePoints must be distinct");
  write_text(input, R"({"objective":["0","1"],"normalization":["1","0"],
    "PositiveMatrixWithPrefactorArray":[{
    "samplePoints":[],"sampleScalings":[],"reducedSampleScalings":[],
    "polynomials":[[[["4","7"],["-1","-1"]]]]}]})");
  converter.refuse("empty", input, "Expected 2 samplePoints, found 0");
  write_text(input, R"({"objective":["0","1"],"normalization":["1","0"],
    "PositiveMatrixWithPrefactorArray":[{
    "samplePoints":["1","1"],"sampleScalings":["1","1"],
    "polynomials":[[[["4","7"],["-1","-1"]]]]}]})");
  converter.refuse("duplicate-coefficients", input,
                   "samplePoints must be distinct");
  write(
    R"("samplePoints":["1","2"],"sampleScalings":["-1","1"],"reducedSampleScalings":["1","1"])");
  converter.refuse("negative", input, "sampleScalings must be positive");
  write(
    R"("samplePoints":["1","2"],"sampleScalings":["1","1"],"reducedSampleScalings":["0","1"])");
  converter.refuse("zero", input, "reducedSampleScalings must be positive");
  write(
    R"("samplePoints":["1","2"],"sampleScalings":["1"],"reducedSampleScalings":["1","1"])");
  converter.refuse("short", input, "sampleScalings");
  write(
    R"("samplePoints":["1","2"],"sampleScalings":["1","1"],"reducedSampleScalings":["1"])");
  converter.refuse("short-reduced", input, "reducedSampleScalings");
  write(R"("samplePoints":["2","1"],"sampleScalings":["1","1"])");
  converter.convert("unsorted", input, 1);
}

TEST_CASE("pmp2sdp: blocks given by sampledValues")
{
  const unsigned int precision = 512, diff_precision = 392;
  const auto data = Test_Config::test_data_dir / "pmp2sdp" / "sampled";
  const int num_procs = GENERATE(1, 2);
  const Converter converter(
    "pmp2sdp/sampledValues/np=" + std::to_string(num_procs),
    {{"--precision", std::to_string(precision)}, {"--outputFormat", "json"}});
  converter.require_close(
    converter.convert("sampled", data / "sampled.json", num_procs),
    converter.convert("polynomials", data / "polynomials.json", num_procs),
    precision, diff_precision);

  const Args make_basis{{"--workingBasisPrecision", "512"}};
  const auto working = converter.convert("working", data / "sampled.json",
                                         num_procs, make_basis);
  REQUIRE(fs::exists(working / "frame" / "DONE"));
  converter.require_close(working,
                          converter.convert("working_polynomials",
                                            data / "polynomials.json",
                                            num_procs, make_basis),
                          precision, diff_precision);
  converter.require_close(
    converter.convert("given", data / "sampled.json", num_procs,
                      {{"--workingBasisFrom", working.string()}}),
    working, precision, diff_precision);
}
}
