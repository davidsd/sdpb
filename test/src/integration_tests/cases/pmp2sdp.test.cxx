#include "integration_tests/common.hxx"

#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>

#include <rapidjson/stringbuffer.h>
#include <rapidjson/writer.h>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace Sdpb
{
namespace fs = std::filesystem;
using namespace std::string_literals;

TEST_CASE("pmp2sdp")
{
  unsigned int precision = 512;
  unsigned int diff_precision = 392;
  Test_Util::Test_Case_Runner::Named_Args_Map default_args{
    {"--precision", std::to_string(precision)},
    {"--verbosity", "debug"},
  };

  SECTION("run")
  {
    std::string input_format = GENERATE("json", "m");
    DYNAMIC_SECTION(input_format)
    {
      auto data_dir = Test_Config::test_data_dir / "pmp2sdp" / input_format;
      auto sdp_orig = data_dir / "sdp_orig";

      for(const std::string &input_filename :
          {"pmp."s + input_format, "file_list.nsv"s})
        DYNAMIC_SECTION(input_filename)
        {
          Test_Util::Test_Case_Runner runner("pmp2sdp/"s + input_format + "/"
                                             + input_filename);
          Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
          args["--input"] = (data_dir / input_filename).string();
          auto sdp_path = (runner.output_dir / "sdp").string();
          args["--output"] = sdp_path;

          runner.create_nested("run").mpi_run(
            {Test_Config::program("pmp2sdp"), args});

          Test_Util::REQUIRE_Equal::diff_sdp(sdp_path, sdp_orig, precision,
                                             diff_precision,
                                             runner.create_nested("diff"));

          REQUIRE(fs::file_size(sdp_path + ".profiling/profiling.0") > 0);
          REQUIRE(fs::file_size(sdp_path + ".profiling/profiling.1") > 0);
        }
    }
  }

  SECTION("outputFormat")
  {
    INFO("Check different --outputFormat options");
    // TODO use input from "1d" and update output
    auto data_dir
      = Test_Config::test_data_dir / "end-to-end_tests" / "1d-old-sampling";

    for(std::string output_format : {"", "bin", "json"})
      {
        auto format_description
          = output_format.empty() ? "default(bin)" : output_format;
        CAPTURE(output_format);
        CAPTURE(format_description);

        DYNAMIC_SECTION(format_description)
        {
          Test_Util::Test_Case_Runner runner("pmp2sdp/outputFormat"s + "/"
                                             + format_description);
          Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
          args["--input"] = (data_dir / "input" / "pmp.json").string();
          auto sdp_path = runner.output_dir / "sdp";
          args["--output"] = sdp_path.string();
          if(!output_format.empty())
            args["--outputFormat"] = output_format;
          runner.create_nested("run").mpi_run(
            {Test_Config::program("pmp2sdp"), args});

          {
            INFO("Check that pmp2sdp actually uses --outputFormat="
                 << format_description);
            auto block_data_0_path
              = sdp_path
                / ("block_data_0."
                   + (output_format.empty() ? "bin" : output_format));
            CAPTURE(block_data_0_path);
            REQUIRE(is_regular_file(block_data_0_path));
          }

          auto sdp_orig = data_dir / "output" / "sdp";

          Test_Util::REQUIRE_Equal::diff_sdp(sdp_path, sdp_orig, precision,
                                             diff_precision,
                                             runner.create_nested("diff"));
        }
      }
  }

  SECTION("constant objective")
  {
    // With 3 z0 + 6 z1 = 1, z0 + 2 z1 is exactly 1/3.
    const bool constant = GENERATE(true, false);
    CAPTURE(constant);
    const Test_Util::Test_Case_Runner runner("pmp2sdp/constant");
    fs::create_directories(runner.output_dir);
    const auto input = runner.output_dir / "pmp.json";
    const auto output = runner.output_dir / "sdp";
    const auto second = constant ? "2"s : "2." + std::string(60, '0') + "1";
    std::ofstream(input) << R"({"objective":["1",")" << second
                         << R"("],"normalization":["3","6"],
             "PositiveMatrixWithPrefactorArray":[{
               "DampedRational":{"constant":"1","base":"0.36787944117144233","poles":[]},
               "polynomials":[[[["1","1"],["2","1"]]]]}]})";
    runner.mpi_run({Test_Config::program("pmp2sdp"),
                    Command::Named_Args_Map{{"--precision", "256"},
                                            {"--input", input.string()},
                                            {"--output", output.string()}}},
                   1);

    std::ifstream objectives(output / "objectives.json");
    rapidjson::IStreamWrapper wrapper(objectives);
    rapidjson::Document data;
    data.ParseStream(wrapper);
    REQUIRE_FALSE(data.HasParseError());
    REQUIRE(data["b"].Size() == 1);
    const auto b = std::stod(data["b"][0].GetString());
    CHECK((b == 0) == constant);
    CHECK(std::stod(data["constant"].GetString()) == 1.0 / 3);
  }

  SECTION("control.json")
  {
    INFO("control.json is valid also if the command contains special "
         "characters");
    const auto data_dir
      = Test_Config::test_data_dir / "end-to-end_tests" / "1d";
    const Test_Util::Test_Case_Runner runner("pmp2sdp/control.json");
    const auto sdp_path = runner.output_dir / "sdp\"quoted\"\\n";

    Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
    args["--input"] = (data_dir / "input" / "pmp.json").string();
    args["--output"] = sdp_path.string();
    runner.mpi_run({Test_Config::program("pmp2sdp"), args}, 2);

    std::ifstream control_json(sdp_path / "control.json");
    rapidjson::IStreamWrapper wrapper(control_json);
    rapidjson::Document control;
    control.ParseStream(wrapper);
    REQUIRE_FALSE(control.HasParseError());
    const std::string command = control["command"].GetString();
    CAPTURE(command);
    REQUIRE(command.find(sdp_path.string()) != std::string::npos);
  }

  SECTION("filesystem errors")
  {
    INFO("pmp2sdp should fail due to invalid input/output arguments");
    auto data_dir = Test_Config::test_data_dir / "end-to-end_tests" / "1d";
    int num_procs = 2;

    auto input = (data_dir / "input" / "pmp.json").string();

    SECTION("sdp_temp_not_empty")
    {
      const Test_Util::Test_Case_Runner runner("pmp2sdp/sdp_temp_not_empty");
      fs::create_directories(runner.output_dir);

      auto sdp_dir = runner.output_dir / "sdp";

      {
        auto sdp_temp_dir = runner.output_dir / "sdp_temp";
        fs::create_directories(runner.output_dir / "sdp_temp");
        std::ofstream os(sdp_temp_dir / "block_info_0.json");
        os << "some data";
      }

      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input;
      args["--output"] = sdp_dir.string();
      // We allow pmp2sdp to overwrite sdp_temp of a run that was stopped
      runner.mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs, 0,
                     "exists and will be overwritten");
    }
    SECTION("sdp_dir_exists")
    {
      INFO("Prohibit writing to existing directory:");
      const Test_Util::Test_Case_Runner runner("pmp2sdp/sdp_dir_exists");
      fs::create_directories(runner.output_dir);

      auto sdp_dir = runner.output_dir / "sdp";
      {
        fs::create_directories(sdp_dir);
        std::ofstream os(sdp_dir / "control.json");
        os << "some data";
      }

      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input;
      args["--output"] = sdp_dir.string();
      // We allow pmp2sdp to overwrite exsiting sdp
      runner.mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs, 0,
                     "exists and will be overwritten");
    }

    SECTION("output ends with '/' or '/.'")
    {
      const Test_Util::Test_Case_Runner runner("pmp2sdp/trailing_separator");
      const auto sdp_dir = runner.output_dir / "sdp";
      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input;
      // The second time it replaces the first one's output
      int run = 0;
      for(const std::string end : {"/", "/", "/."})
        {
          CAPTURE(run, end);
          args["--output"] = sdp_dir.string() + end;
          runner.create_nested("run-" + std::to_string(run++))
            .mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs);
          REQUIRE(fs::exists(sdp_dir / "control.json"));
          REQUIRE(!fs::exists(sdp_dir / "_temp"));
          REQUIRE(!fs::exists(runner.output_dir / "sdp_temp"));
        }
      REQUIRE(fs::exists(runner.output_dir / "sdp.profiling/profiling.0"));
    }

    SECTION("link to an SDP")
    {
      INFO("Only the link is removed, never what it points to.");
      const Test_Util::Test_Case_Runner runner("pmp2sdp/link_to_sdp");
      const auto target = runner.output_dir / "target";
      const auto link = runner.output_dir / "link";
      fs::create_directories(target);
      for(const auto name : {"control.json", "notes.txt"})
        std::ofstream(target / name) << "some data";
      int run = 0;
      for(const std::string end : {"", "/", "/."})
        {
          CAPTURE(end);
          fs::remove_all(link);
          fs::create_directory_symlink(fs::absolute(target), link);
          const Test_Util::Test_Case_Runner::Named_Args_Map args{
            {"--input", input},
            {"--output", link.string() + end},
            {"--precision", "200"}};
          runner.create_nested("run-" + std::to_string(run++))
            .mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs);
          REQUIRE(!fs::is_symlink(link));
          REQUIRE(fs::exists(link / "pmp_info.json"));
          REQUIRE(fs::file_size(target / "control.json") == 9);
          REQUIRE(fs::file_size(target / "notes.txt") == 9);
        }
    }

    SECTION("sdp_zip_exists")
    {
      const Test_Util::Test_Case_Runner runner("pmp2sdp/sdp_zip_exists");
      const auto sdp_zip = runner.output_dir / "sdp.zip";
      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input;
      args["--output"] = sdp_zip.string();
      args["--zip"] = "";
      const auto run = [&](const std::string &name) {
        runner.create_nested(name).mpi_run(
          {Test_Config::program("pmp2sdp"), args}, num_procs);
      };
      run("first");
      const auto size = fs::file_size(sdp_zip);
      // A run that is stopped while it writes leaves a part of the zip
      fs::resize_file(sdp_zip, size / 2);
      permissions(sdp_zip, fs::perms::owner_read);
      run("second");
      REQUIRE(fs::file_size(sdp_zip) == size);
    }

    SECTION("part of an SDP")
    {
      INFO("A run that is stopped while it removes an old SDP can leave a "
           "part of it without control.json. The next run replaces that.");
      const Test_Util::Test_Case_Runner runner("pmp2sdp/part_of_an_sdp");
      const auto sdp_dir = runner.output_dir / "sdp";
      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input;
      args["--output"] = sdp_dir.string();
      runner.create_nested("first").mpi_run(
        {Test_Config::program("pmp2sdp"), args}, num_procs);
      for(const auto name : {"control.json", "block_info_0.json"})
        REQUIRE(fs::remove(sdp_dir / name));
      runner.create_nested("second").mpi_run(
        {Test_Config::program("pmp2sdp"), args}, num_procs, 0,
        "exists and will be overwritten");
      for(const auto name : {"control.json", "block_info_0.json"})
        REQUIRE(fs::exists(sdp_dir / name));
    }

    SECTION("output beyond a new directory")
    {
      INFO("There is nothing at new/../photos.zip before pmp2sdp makes the "
           "directory new.");
      const Test_Util::Test_Case_Runner runner("pmp2sdp/beyond_new_directory");
      const auto photos = runner.output_dir / "photos.zip";
      fs::create_directories(runner.output_dir);
      std::ofstream(photos) << "some data";
      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input;
      args["--output"] = (runner.output_dir / "new/../photos.zip").string();
      args["--zip"] = "";
      runner.mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs, 1,
                     "not an SDP");
      REQUIRE(fs::file_size(photos) == 9);
    }

    SECTION("not_an_sdp")
    {
      INFO("pmp2sdp should delete only what it has written. The input can't "
           "be read: the output is checked before.");
      const Test_Util::Test_Case_Runner runner("pmp2sdp/not_an_sdp");
      const auto write = [&](const fs::path &path) {
        fs::create_directories(path.parent_path());
        std::ofstream(path) << "some data";
      };
      const auto invalid_input = runner.output_dir / "invalid.json";
      write(invalid_input);
      const auto check_refused
        = [&](const std::string &output, const fs::path &kept_file,
              const std::string &message) {
            write(kept_file);
            Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
            args["--input"] = invalid_input.string();
            args["--output"] = (runner.output_dir / output).string();
            runner.create_nested("run_" + output)
              .mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs, 1,
                       message);
            REQUIRE(fs::file_size(kept_file) == 9);
          };
      const std::string not_an_sdp = "not an SDP";
      check_refused("directory", runner.output_dir / "directory/a/file",
                    not_an_sdp);
      check_refused("file", runner.output_dir / "file", not_an_sdp);
      check_refused("sdp", runner.output_dir / "sdp_temp/some_file.json",
                    "pmp2sdp did not write");
    }

    SECTION("invalid_nsv")
    {
      INFO("pmp2sdp should fail on an incorrect .nsv");
      const Test_Util::Test_Case_Runner runner("pmp2sdp/invalid_nsv");
      fs::create_directories(runner.output_dir);
      auto invalid_nsv
        = (runner.output_dir / "invalid_file_list.nsv").string();
      {
        std::ofstream os(invalid_nsv);
        os << "no_such_file.xml";
      }

      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = invalid_nsv;
      const auto sdp_path = runner.output_dir / "sdp";
      args["--output"] = sdp_path.string();
      fs::create_directories(sdp_path);
      std::ofstream(sdp_path / "control.json") << "some data";

      runner.mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs, 1,
                     "No such file");
      INFO("The SDP from an earlier run is still there");
      REQUIRE(exists(sdp_path / "control.json"));
    }
  }

  SECTION("labels")
  {
    INFO("pmp_info.json should have the label of each constraint, "
         "and none if the input gives none");
    const Test_Util::Test_Case_Runner runner("pmp2sdp/labels");
    const std::vector<std::string> labels{
      "\"odd\", spin 1", "", "even, spin 0", "even, spin 0", "", "x"};
    rapidjson::Document pmp;
    auto &allocator = pmp.GetAllocator();
    pmp.Parse(R"({"objective": ["0", "-1"], "normalization": ["1", "0"],
                  "PositiveMatrixWithPrefactorArray": []})");
    for(const auto &label : labels)
      {
        rapidjson::Document constraint(&allocator);
        constraint.Parse(R"({"polynomials": [[[["1", "1"], ["1"]]]]})");
        if(!label.empty())
          constraint.AddMember(
            "label", rapidjson::Value(label.c_str(), allocator), allocator);
        pmp["PositiveMatrixWithPrefactorArray"].PushBack(constraint,
                                                         allocator);
      }
    rapidjson::StringBuffer buffer;
    rapidjson::Writer<rapidjson::StringBuffer> writer(buffer);
    pmp.Accept(writer);
    fs::create_directories(runner.output_dir);
    const auto input = runner.output_dir / "pmp.json";
    std::ofstream(input) << buffer.GetString();

    Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
    args["--input"] = input.string();
    args["--output"] = (runner.output_dir / "sdp").string();
    runner.mpi_run({Test_Config::program("pmp2sdp"), args}, 2);

    std::ifstream is(runner.output_dir / "sdp/pmp_info.json");
    rapidjson::IStreamWrapper wrapper(is);
    rapidjson::Document pmp_info;
    pmp_info.ParseStream(wrapper);
    REQUIRE(!pmp_info.HasParseError());
    REQUIRE(pmp_info.Size() == labels.size());
    for(const auto &block : pmp_info.GetArray())
      {
        const auto index = block["index"].GetInt();
        CAPTURE(index);
        const std::string label
          = block.HasMember("label") ? block["label"].GetString() : "";
        REQUIRE(label == labels.at(index));
      }
  }

  SECTION("duplicate objectives")
  {
    INFO("Two PMP files having same objective vector.");
    INFO("pmp2sdp should not fail, see "
         "https://github.com/davidsd/sdpb/issues/251");
    INFO("Same input as end-to-end_tests/1d-constraints/pmp.xml, but split "
         "into two files");

    auto data_dir
      = Test_Config::test_data_dir / "pmp2sdp" / "duplicate-objectives";
    int num_procs = GENERATE(1, 2);
    auto input_nsv = (data_dir / "pmp.nsv").string();

    DYNAMIC_SECTION("num_procs=" << num_procs)
    {
      const Test_Util::Test_Case_Runner runner(
        "pmp2sdp/duplicate-objectives/num_procs=" + std::to_string(num_procs));

      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input_nsv;
      auto sdp_path = (runner.output_dir / "sdp").string();
      args["--output"] = sdp_path;

      runner.create_nested("run").mpi_run(
        {Test_Config::program("pmp2sdp"), args}, num_procs);

      auto sdp_orig = Test_Config::test_data_dir / "end-to-end_tests"
                      / "1d-constraints" / "output" / "sdp";
      Test_Util::REQUIRE_Equal::diff_sdp(sdp_path, sdp_orig, precision,
                                         diff_precision,
                                         runner.create_nested("diff"));
    }
  }

  SECTION("objectives are different")
  {
    INFO("pmp2sdp should fail because two files have different objectives");

    auto data_dir
      = Test_Config::test_data_dir / "pmp2sdp" / "wrong-objectives";
    int num_procs = GENERATE(1, 2);
    auto input_nsv = (data_dir / "pmp.nsv").string();

    DYNAMIC_SECTION("num_procs=" << num_procs)
    {
      const Test_Util::Test_Case_Runner runner(
        "pmp2sdp/wrong-objectives/num_procs=" + std::to_string(num_procs));

      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input_nsv;
      auto sdp_path = (runner.output_dir / "sdp").string();
      args["--output"] = sdp_path;
      runner.mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs, 1,
                     "Found different objective vectors in the input:");
    }
  }
}
}
