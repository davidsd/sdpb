#include "integration_tests/common.hxx"
#include "integration_tests/util/Float.hxx"
#include "integration_tests/util/Parse_Sdpb_Out_Json.hxx"
#include "integration_tests/util/Parse_Sdpb_Out_Txt.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>
#include <algorithm>
#include <csignal>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <regex>

namespace Sdpb
{
namespace fs = std::filesystem;
using Test_Util::REQUIRE_Equal::diff;

TEST_CASE("sdpb")
{
  INFO("SDPB tests for a simple one-dimensional problem:");
  INFO("maximize (-y) s.t. (1 + x^4 + y * (x^4 / 12 + x^2)) >= 0)");
  // default sdp input file
  auto sdp_path = Test_Config::test_data_dir / "end-to-end_tests" / "1d"
                  / "output" / "sdp";
  CAPTURE(sdp_path);

  const int num_procs = std::min(2, Test_Config::max_sdpb_processes);

  const Test_Util::Test_Case_Runner::Named_Args_Map default_args{
    {"--sdpDir", sdp_path.string()},
    {"--precision", "1024"},
    {"--noFinalCheckpoint", ""},
  };

  // Set appropriate checkpoint and out dirs, the run SDPB.
  auto run_sdpb_set_out_ck_dirs
    = [](const Test_Util::Test_Case_Runner &runner,
         Test_Util::Test_Case_Runner::Named_Args_Map &args, int num_procs = 2,
         int required_exit_code = 0,
         const std::string &required_error_msg = "") -> void {
    args["--checkpointDir"] = (runner.output_dir / "ck").string();
    args["--outDir"] = (runner.output_dir / "out").string();
    // We removed obsolete --procsPerNode from end-to-end.test.cxx,
    // but we keep it here to check backward compatibility,
    // i.e. SDPB shouldn't fail when we pass this option.
    args["--procsPerNode"] = std::to_string(num_procs);
    runner.mpi_run({Test_Config::program("sdpb"), args}, num_procs,
                   required_exit_code, required_error_msg);
  };

  // create file with readonly premissions
  auto create_readonly = [](const fs::path &path) {
    if(path.has_parent_path())
      create_directories(path.parent_path());
    std::ofstream os(path);
    os << "";
    fs::permissions(path, fs::perms::others_read);
  };

  SECTION("io_tests")
  {
    INFO("Check that sdpb fails on different IO errors.");
    SECTION("write_profile")
    {
      int max_iterations = GENERATE(1, 2);
      DYNAMIC_SECTION("--maxIterations=" << max_iterations)
      {
        Test_Util::Test_Case_Runner runner(
          "sdpb/io_tests/write_profile/--maxIterations="
          + std::to_string(max_iterations));
        auto args = default_args;
        args["--maxIterations"] = std::to_string(max_iterations);
        args["--verbosity"] = "2";

        create_readonly(runner.output_dir / "ck.profiling/profiling.0");
        run_sdpb_set_out_ck_dirs(runner, args, num_procs);

        {
          INFO(
            "ck.profiling/ exists, SDPB should rename it to ck.profiling.0/");
          INFO("Then SDPB should create ck.profiling/profiling.*");
          REQUIRE(exists(runner.output_dir / "ck.profiling.0"));
          for(int rank = 0; rank < num_procs; ++rank)
            {
              auto profiling_path = runner.output_dir / "ck.profiling"
                                    / ("profiling." + std::to_string(rank));
              REQUIRE(fs::file_size(profiling_path) > 0);
              // At --verbosity debug the profile keeps the timers that
              // have finished, not only the ones still running
              std::ifstream is(profiling_path);
              const std::string profile((std::istreambuf_iterator<char>(is)),
                                        {});
              CAPTURE(profiling_path);
              REQUIRE(profile.find("\"sdpb.solve.read_sdp\"")
                      != std::string::npos);
              REQUIRE(profile.find("\"sdpb.solve.run.iter_1\"")
                      != std::string::npos);
            }
        }
      }
    }

    for(std::string name : {"out.txt.tmp", "out.json.tmp", "x_0.txt", "y.txt",
                            "X_matrix_0.txt", "Y_matrix_0.txt"})
      {
        DYNAMIC_SECTION(name)
        {
          Test_Util::Test_Case_Runner runner("sdpb/io_tests/" + name);
          auto args = default_args;
          args["--maxIterations"] = "1";
          args["--writeSolution"] = "x,y,X,Y";

          args.erase("--noFinalCheckpoint");
          create_readonly(runner.output_dir / "out" / name);
          // Block writing, even after both earlier reports are removed.
          const auto out_txt = runner.output_dir / "out" / "out.txt";
          std::ofstream(out_txt) << "old";
          const auto out_json = runner.output_dir / "out" / "out.json";
          std::ofstream(out_json) << "{}";

          run_sdpb_set_out_ck_dirs(runner, args, num_procs, 1,
                                   "Error when writing to");

          if(name == "out.txt.tmp" || name == "out.json.tmp")
            REQUIRE(!exists(runner.output_dir / "ck/checkpoint.json"));
          REQUIRE(!exists(out_txt));
          REQUIRE(!exists(out_json));
        }
      }

    for(const std::string solver : {"sdpb", "sdpa"})
      {
        DYNAMIC_SECTION("result_files_" << solver)
        {
          INFO("Only a run that finishes writes the result files.");
          const bool is_sdpa = solver == "sdpa";
          // No spaces: the runner passes the paths in one command string
          const std::string name = "sdpb/io_tests/result_files_" + solver;
          auto args = default_args;
          if(is_sdpa)
            args["--sdpDir"] = (Test_Config::test_data_dir / "end-to-end_tests"
                                / "sdpa/example1/input/example1.dat-s")
                                 .string();
          args["--writeSolution"] = "x,X,Y";
          std::vector<std::string> result_files
            = {is_sdpa ? "x.txt" : "x_0.txt", "X_matrix_0.txt",
               "Y_matrix_0.txt", "out.txt", "out.json"};
          if(!is_sdpa)
            result_files.push_back("c_minus_By/c_minus_By.json");

          SECTION("without_an_answer")
          {
            const Test_Util::Test_Case_Runner runner(name
                                                     + "/without_an_answer");
            args["--maxComplementarity"] = "1";
            run_sdpb_set_out_ck_dirs(runner, args, num_procs);

            const auto out_dir = runner.output_dir / "out";
            for(const auto &file : result_files)
              {
                CAPTURE(file);
                REQUIRE(exists(out_dir / file));
              }
            const Parse_Sdpb_Out_Txt out_txt(out_dir / "out.txt");
            REQUIRE(out_txt.terminate_reason == "maxComplementarity exceeded");
            const Parse_Sdpb_Out_Json out_json(out_dir / "out.json");
            REQUIRE(out_json.terminate_reason_name
                    == "MaxComplementarityExceeded");
          }

          SECTION("no_checkpoint")
          {
            INFO("sdpb fails after the solve: it can't write its checkpoint.");
            const Test_Util::Test_Case_Runner runner(name + "/no_checkpoint");
            args["--maxIterations"] = "1";
            args.erase("--noFinalCheckpoint");
            const auto checkpoint_dir = runner.output_dir / "ck";
            fs::create_directories(checkpoint_dir);
            fs::permissions(checkpoint_dir,
                            fs::perms::owner_read | fs::perms::owner_exec);
            run_sdpb_set_out_ck_dirs(runner, args, num_procs, 1);
            fs::permissions(checkpoint_dir, fs::perms::owner_all);

            const auto out_dir = runner.output_dir / "out";
            REQUIRE(exists(out_dir / "iterations.json"));
            for(const auto &file : result_files)
              {
                CAPTURE(file);
                REQUIRE(!exists(out_dir / file));
              }
          }
        }
      }

    SECTION("out.json")
    {
      Test_Util::Test_Case_Runner runner("sdpb/io_tests/out.json");
      auto args = default_args;
      args["--maxIterations"] = "1";
      run_sdpb_set_out_ck_dirs(runner, args, num_procs);

      const auto out_dir = runner.output_dir / "out";
      REQUIRE(!exists(out_dir / "out.json.tmp"));
      Parse_Sdpb_Out_Json out_json(out_dir / "out.json");
      Parse_Sdpb_Out_Txt out_txt(out_dir / "out.txt");
      const auto &doc = out_json.document;

      REQUIRE(out_json.terminate_reason_name == "MaxIterationsExceeded");
      REQUIRE(out_json.terminate_reason == "maxIterations exceeded");
      REQUIRE(out_json.terminate_reason == out_txt.terminate_reason);
      for(const auto &[key, value] : out_json.float_map)
        {
          CAPTURE(key);
          REQUIRE(value == out_txt.float_map.at(key));
        }
      {
        INFO("primalError is the larger of its two parts");
        const Float P_err(out_json.get_string("primalErrorMatrix"));
        const Float p_err(out_json.get_string("primalErrorVector"));
        CAPTURE(P_err, p_err);
        REQUIRE(P_err >= 0);
        REQUIRE(p_err >= 0);
        REQUIRE(std::max(P_err, p_err)
                == out_json.float_map.at("primalError"));
        // In this problem |P| >> |p| in every iteration (3.8e19 and 0.38
        // after this test's one iteration, 2e-87 and 2e-107 at the end):
        // catches the two swapped
        REQUIRE(P_err > p_err);
      }
      REQUIRE(doc["runtimeSeconds"].IsInt64());
      REQUIRE(doc["runtimeSeconds"].GetInt64()
              == static_cast<int64_t>(out_txt.float_map.at("Solver runtime")));

      // e.g. 2026-12-05T13:45:00Z
      const std::regex iso_8601(R"(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z)");
      const auto start_time = out_json.get_string("startTime");
      const auto end_time = out_json.get_string("endTime");
      CAPTURE(start_time, end_time);
      REQUIRE(std::regex_match(start_time, iso_8601));
      REQUIRE(std::regex_match(end_time, iso_8601));
      REQUIRE(start_time <= end_time);

      REQUIRE(!out_json.get_string("sdpbVersion").empty());

      REQUIRE(doc["commandLine"].IsArray());
      std::vector<std::string> command_line;
      for(const auto &arg : doc["commandLine"].GetArray())
        {
          REQUIRE(arg.IsString());
          command_line.emplace_back(arg.GetString());
        }
      CAPTURE(command_line);
      REQUIRE(command_line.size() > 1);
      REQUIRE(fs::path(command_line.front()).filename() == "sdpb");
      for(const auto &[key, value] : args)
        {
          CAPTURE(key);
          const auto it
            = std::find(command_line.begin(), command_line.end(), key);
          REQUIRE(it != command_line.end());
          if(!value.empty())
            {
              REQUIRE(std::next(it) != command_line.end());
              REQUIRE(*std::next(it) == value);
            }
        }

      REQUIRE(doc["mpiProcesses"].GetInt() == num_procs);
      // The tests run on one machine
      REQUIRE(doc["nodes"].GetInt() == 1);
      const auto rss_per_process = doc["maxRssPerProcessBytes"].GetUint64();
      const auto rss_per_node = doc["maxRssPerNodeBytes"].GetUint64();
      // Any SDPB process takes more than 4 MiB (catches KiB taken for bytes)
      REQUIRE(rss_per_process > 4 * 1024 * 1024);
      REQUIRE(rss_per_node >= rss_per_process);
    }

    SECTION("block_name")
    {
      INFO("block_name in iterations.json is the block with the largest "
           "condition number. Check iterations where this is a block of Y.");
      const auto data_dir = Test_Config::test_data_dir / "end-to-end_tests";
      auto check_last_iterations =
        [&](const std::string &name,
            Test_Util::Test_Case_Runner::Named_Args_Map args,
            const size_t num_iterations, const size_t num_checked,
            const std::string &expected) {
          CAPTURE(name);
          Test_Util::Test_Case_Runner runner("sdpb/io_tests/block_name/"
                                             + name);
          args["--maxIterations"] = std::to_string(num_iterations);
          run_sdpb_set_out_ck_dirs(runner, args, num_procs);

          std::ifstream is(runner.output_dir / "out" / "iterations.json");
          rapidjson::IStreamWrapper wrapper(is);
          rapidjson::Document iterations;
          iterations.ParseStream(wrapper);
          REQUIRE(iterations.IsArray());
          REQUIRE(iterations.Size() == num_iterations);
          for(size_t i = num_iterations - num_checked; i < num_iterations; ++i)
            {
              CAPTURE(i);
              const std::string block_name
                = iterations[i]["block_name"].GetString();
              CHECK(block_name == expected);
            }
        };
      SECTION("sdpb")
      {
        auto args = default_args;
        args["--sdpDir"]
          = (data_dir / "1d-old-sampling" / "output" / "sdp").string();
        args["--precision"] = "768";
        // With the centrality correction and longer steps, Y leads at
        // iterations 7 and 8. The Schur complement leads again at 9.
        check_last_iterations("sdpb", args, 8, 2, "Y_cholesky.block_0_0");
      }
      SECTION("sdpa")
      {
        auto args = default_args;
        args["--sdpDir"]
          = (data_dir / "sdpa" / "example1" / "input" / "example1.dat-s")
              .string();
        args["--precision"] = "200";
        args["--initialMatrixScalePrimal"] = "1e4";
        args["--initialMatrixScaleDual"] = "1e4";
        check_last_iterations("sdpa", args, 5, 3, "Y_cholesky.block_0");
      }
    }

    SECTION("checkpoint precision")
    {
      INFO("A binary checkpoint can be read at a precision other than the one "
           "that it was written with.");
      Test_Util::Test_Case_Runner runner("sdpb/io_tests/checkpoint_precision");
      // Reads the numbers of out.txt
      const Float_Binary_Precision float_precision(768, 600);
      auto args = default_args;
      args["--precision"] = "768";
      args["--maxIterations"] = "2";
      args.erase("--noFinalCheckpoint");
      run_sdpb_set_out_ck_dirs(runner.create_nested("write"), args, num_procs);
      const Parse_Sdpb_Out_Txt written(runner.output_dir / "write" / "out"
                                       / "out.txt");
      args["--initialCheckpointDir"] = args.at("--checkpointDir");
      args["--maxIterations"] = "0";
      for(const std::string precision : {"640", "1000"})
        {
          CAPTURE(precision);
          args["--precision"] = precision;
          run_sdpb_set_out_ck_dirs(runner.create_nested(precision), args,
                                   num_procs);
          const Parse_Sdpb_Out_Txt read(runner.output_dir / precision / "out"
                                        / "out.txt");
          for(const std::string key : {"primalObjective", "dualObjective"})
            {
              CAPTURE(key);
              DIFF(read.float_map.at(key), written.float_map.at(key));
            }
        }
    }

    SECTION("SIGTERM")
    {
      INFO("sdpb writes its results and exits with code 15 (SIGTERM).");
      Test_Util::Test_Case_Runner runner("sdpb/io_tests/SIGTERM");
      auto args = default_args;
      const auto out_dir = runner.output_dir / "out";
      const auto exit_code_path = runner.output_dir / "exit_code";
      const auto script_path = runner.output_dir / "run.sh";
      args["--outDir"] = out_dir.string();
      args["--checkpointDir"] = (runner.output_dir / "ck").string();
      // Its 98 blocks take long enough to stop them
      args["--sdpDir"]
        = (Test_Config::test_data_dir / "end-to-end_tests"
           / "dfibo-0-0-j=3-c=3.0000-d=3-s=6" / "output" / "sdp")
            .string();
      args["--dualityGapThreshold"] = "0";
      args["--maxComplementarity"] = "1e100000";
      args["--maxIterations"] = "1000000000";
      args["--maxRuntime"] = "100";
      fs::create_directories(runner.output_dir);
      // A script, since mpirun would kill sdpb soon after passing SIGTERM on.
      // It sends the signal after the first iteration.
      std::ofstream(script_path)
        << Command(Test_Config::program("sdpb"), args) << " &\n"
        << "pid=$!\n"
        << "while kill -0 $pid && ! grep -qs '\"iteration\"' "
        << (out_dir / "iterations.json").string() << "; do sleep 0.01; done\n"
        << "kill -TERM $pid\n"
        << "wait $pid\n"
        << "echo $? > " << exit_code_path.string() << "\n";
      runner.mpi_run({"sh", {script_path.string()}}, 1);

      int exit_code = -1;
      std::ifstream(exit_code_path) >> exit_code;
      REQUIRE(exit_code == SIGTERM);
      const Parse_Sdpb_Out_Json out_json(out_dir / "out.json");
      REQUIRE(out_json.terminate_reason_name == "SIGTERM_Received");
      INFO("The checkpoint is written in spite of --noFinalCheckpoint");
      REQUIRE(exists(runner.output_dir / "ck" / "checkpoint.json"));
    }

    SECTION("input_corruption")
    {
      Test_Util::Test_Case_Runner runner("sdpb/io_tests/input_corruption");
      auto sdp_corrupted = runner.output_dir / "sdp_corrupted.zip";
      fs::create_directories(runner.output_dir);
      std::ofstream os(sdp_corrupted);
      os << "any bytes to corrupt zip archive";

      auto args = default_args;
      args["--sdpDir"] = sdp_corrupted.string();
      args["--maxIterations"] = "1";

      run_sdpb_set_out_ck_dirs(runner, args, num_procs, 1);
    }

    SECTION("checkpoint_read")
    {
      Test_Util::Test_Case_Runner runner("sdpb/io_tests/checkpoint_read");
      auto args = default_args;
      args["--maxIterations"] = "1";
      args["--writeSolution"] = "x,y,X,Y";
      // We'll need a checkpoint in this case
      args.erase("--noFinalCheckpoint");

      run_sdpb_set_out_ck_dirs(runner, args);

      INFO("Check reading from checkpoint...");
      run_sdpb_set_out_ck_dirs(runner, args);

      {
        INFO("Add extra checkpoint file => loading error");
        std::ofstream os(args["--checkpointDir"] + "/checkpoint_2_"
                         + std::to_string(num_procs));
        os << "any bytes";
        const Test_Util::Test_Case_Runner runner_extra_ck_file
          = runner.create_nested("extra_ck_file");
        runner_extra_ck_file.mpi_run({Test_Config::program("sdpb"), args},
                                     num_procs, 1,
                                     "unexpected checkpoint file");
      }

      {
        INFO("Remove checkpoint file of the last process => loading error");
        fs::remove(args["--checkpointDir"] + "/checkpoint_2_"
                   + std::to_string(num_procs - 1));
        const Test_Util::Test_Case_Runner runner_missing_ck_file
          = runner.create_nested("missing_ck_file");
        runner_missing_ck_file.mpi_run({Test_Config::program("sdpb"), args},
                                       num_procs, 1,
                                       "Cannot find checkpoint file");
      }

      INFO("now use outDir as checkpoint, "
           "remove read permissions => fail to read");
      args["--initialCheckpointDir"] = args["--outDir"];
      args["--outDir"] = (runner.output_dir / "restart").string();
      fs::permissions(runner.output_dir / "out" / "X_matrix_0.txt",
                      fs::perms::none);
      const Test_Util::Test_Case_Runner runner_noread
        = runner.create_nested("noread");
      runner_noread.mpi_run({Test_Config::program("sdpb"), args}, num_procs, 1,
                            "Unable to open checkpoint file");
    }

    SECTION("checkpoint_corrupt")
    {
      Test_Util::Test_Case_Runner runner("sdpb/io_tests/checkpoint_corrupt");
      auto args = default_args;
      args["--maxIterations"] = "1";
      args["--writeSolution"] = "x,y,X,Y";
      run_sdpb_set_out_ck_dirs(runner, args);

      INFO("corrupt X_matrix file: remove all data after first two lines");
      auto X_matrix = (fs::path(args["--outDir"]) / "X_matrix_0.txt");
      {
        std::ifstream is(X_matrix);
        std::string line_0, line_1;
        std::getline(is, line_0);
        std::getline(is, line_1);
        is.close();

        std::ofstream os(X_matrix);
        os << line_0 << std::endl;
        os << line_1 << std::endl;
      }

      INFO("try to read checkpoint with corrupted X_matrix");
      args["--initialCheckpointDir"] = args["--outDir"];
      args["--outDir"] = (runner.output_dir / "restart").string();
      const Test_Util::Test_Case_Runner runner_corrupt
        = runner.create_nested("read_corrupt");
      runner_corrupt.mpi_run({Test_Config::program("sdpb"), args}, num_procs,
                             1, "Missing entry (0,1) in");
    }
  }
}
namespace
{
// Entries of a vector written by write_matrix() ("<N> 1", then N entries)
std::vector<std::string> read_vector_txt(const fs::path &path)
{
  CAPTURE(path);
  std::ifstream is(path);
  size_t height = 0, width = 0;
  is >> height >> width;
  REQUIRE(is.good());
  REQUIRE(width == 1);
  std::vector<std::string> entries(height);
  for(auto &entry : entries)
    is >> entry;
  REQUIRE(!is.fail());
  return entries;
}

// "normalization" of normalization.json, as the strings in the file
std::vector<std::string> read_normalization_json(const fs::path &path)
{
  CAPTURE(path);
  std::ifstream is(path);
  REQUIRE(is.good());
  rapidjson::IStreamWrapper wrapper(is);
  rapidjson::Document document;
  document.ParseStream(wrapper);
  std::vector<std::string> result;
  for(const auto &value : document["normalization"].GetArray())
    result.emplace_back(value.GetString());
  return result;
}
}

TEST_CASE("sdpb_z_normalization")
{
  INFO("z.txt must satisfy n.z == 1 as written: z_k = (1 - sum_{i!=k} "
       "n_i z_i) / n_k formed and written at SDPB's precision gives n.z far "
       "from 1 when |n_i z_i| >> 2^precision, e.g. after a dual feasible "
       "jump.");
  INFO("Here: the 1d problem with a normalization of many digits, "
       "--precision=64, and a hand-made y = -1.23e60 loaded from a text "
       "checkpoint; SDPB stops at once (--maxIterations=0) and writes z.");
  Test_Util::Test_Case_Runner runner("sdpb_z_normalization");
  const auto &dir = runner.output_dir;
  fs::create_directories(dir);
  const int num_procs = 2;

  // The 1d problem with normalization 1/sqrt(2), 1/pi (200 digits; k = 0)
  // and a huge y (input/y.txt)
  const auto input_dir = Test_Config::test_data_dir / "end-to-end_tests"
                         / "1d-z-normalization" / "input";
  const auto pmp_path = input_dir / "pmp.json";
  const auto sdp_path = dir / "sdp";
  runner.create_nested("pmp2sdp").mpi_run(
    {Test_Config::program("pmp2sdp"),
     {{"--input", pmp_path.string()},
      {"--output", sdp_path.string()},
      {"--precision", "1024"},
      // json, so that SDPB can read it at another precision
      {"--outputFormat", "json"}}},
    num_procs);

  const Test_Util::Test_Case_Runner::Named_Args_Map args{
    {"--sdpDir", sdp_path.string()},
    {"--precision", "64"},
    {"--noFinalCheckpoint", ""},
  };
  // One iteration, to get a text checkpoint (x, y, X, Y)
  const auto out_1 = dir / "out_1";
  {
    auto a = args;
    a["--maxIterations"] = "1";
    a["--writeSolution"] = "x,y,X,Y";
    a["--outDir"] = out_1.string();
    a["--checkpointDir"] = (dir / "ck_1").string();
    runner.create_nested("sdpb_1").mpi_run({Test_Config::program("sdpb"), a},
                                          num_procs);
  }
  // Replace y by a huge one
  fs::copy_file(input_dir / "y.txt", out_1 / "y.txt",
                fs::copy_options::overwrite_existing);
  const auto out_2 = dir / "out_2";
  {
    auto a = args;
    a["--maxIterations"] = "0";
    a["--writeSolution"] = "y,z";
    a["--outDir"] = out_2.string();
    a["--checkpointDir"] = out_1.string();
    const auto sdpb_2 = runner.create_nested("sdpb_2");
    sdpb_2.mpi_run({Test_Config::program("sdpb"), a}, num_procs);

    INFO("the z.txt self-check prints no warning");
    std::ifstream is(sdpb_2.stderr_path);
    const std::string stderr_text((std::istreambuf_iterator<char>(is)),
                                  std::istreambuf_iterator<char>());
    CAPTURE(stderr_text);
    REQUIRE(stderr_text.find("n.z") == std::string::npos);
  }

  const auto z = read_vector_txt(out_2 / "z.txt");
  const auto y = read_vector_txt(out_2 / "y.txt");
  const auto n = read_normalization_json(sdp_path / "normalization.json");
  REQUIRE(z.size() == 2);
  REQUIRE(y.size() == 1);
  REQUIRE(n.size() == 2);
  CAPTURE(z, y, n);

  INFO("z_i (i != k = 0) are written as y.txt writes y");
  DIFF(std::vector<std::string>(z.begin() + 1, z.end()), y);

  INFO("|z_1| must be the huge y");
  Scoped_Boost_Float_Precision precision(5000);
  REQUIRE(abs(Boost_Float(z[1])) > 1e59);

  INFO("n.z == 1 for the written decimals, to 2^-64 (at 5000 bits)");
  Boost_Float nz = 0;
  for(size_t i = 0; i < z.size(); ++i)
    nz += Boost_Float(n[i]) * Boost_Float(z[i]);
  const Boost_Float error = abs(nz - 1);
  CAPTURE(error);
  REQUIRE(error <= ldexp(Boost_Float(1), -64));
}
}
