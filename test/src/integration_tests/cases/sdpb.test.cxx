#include "integration_tests/common.hxx"
#include "integration_tests/util/Float.hxx"
#include "integration_tests/util/Parse_Sdpb_Out_Txt.hxx"
#include "sdpb_util/Boost_Float.hxx"
#include <gmpxx.h>
#include <algorithm>
#include <cmath>
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>
#include <rapidjson/stringbuffer.h>
#include <rapidjson/writer.h>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <optional>
#include <tuple>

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

  int num_procs = 2;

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

  SECTION("input digits")
  {
    INFO("SDPB cuts the decimals of a JSON SDP to the working precision plus "
         "20 guard digits before GMP converts them; "
         "SDPB_TEST_HOOKS=full_input_digits converts every digit, as before. "
         "The 1d SDP's entries have about 230 digits, so at 512 bits they "
         "are cut. Each run must say which path it took (its parameters, "
         "printed at the start), and both must give the same solution to "
         "the working precision less 128 bits.");
    constexpr unsigned precision = 512;
    const std::vector<std::string> out_txt_keys{
      "terminateReason", "primalObjective", "dualObjective"};
    const std::vector<std::string> files{"out.txt", "y.txt", "x_0.txt"};
    const auto read = [](const fs::path &path) {
      std::ifstream is(path);
      return std::string((std::istreambuf_iterator<char>(is)),
                         std::istreambuf_iterator<char>());
    };
    const auto run = [&](const std::string &name, const std::string &hooks) {
      Test_Util::Test_Case_Runner runner("sdpb/input_digits/" + name);
      auto args = default_args;
      args["--precision"] = std::to_string(precision);
      Test_Util::Env_Guard env_guard({{"SDPB_TEST_HOOKS", hooks}});
      run_sdpb_set_out_ck_dirs(runner, args, 1);
      return std::make_pair(runner.output_dir / "out",
                            read(runner.stdout_path));
    };
    const auto [default_out, default_log] = run("default", "");
    REQUIRE(default_log.find("truncateInputDigits          = true")
            != std::string::npos);
    const auto [full_out, full_log] = run("full", "full_input_digits");
    REQUIRE(full_log.find("truncateInputDigits          = false")
            != std::string::npos);
    Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(
      full_out, default_out, precision, precision - 128, files, out_txt_keys);
  }

  SECTION("fixed-width kernels")
  {
    INFO("Below 960 bits SDPB computes the bilinear pairings, the search "
         "direction, the Schur complement, the products, the constraint sums "
         "and the Choleskys of X and Y on fixed-width floats. The test hooks "
         "no_fixed_width (El's BigFloat kernels) and fixed_width_limbs=N (the "
         "fixed-width kernels on more limbs than the precision needs) run the "
         "reference paths. Each run must say it took the hook (its "
         "parameters, printed at the start) and give the default run's "
         "solution to the working precision less 128 bits.");
    // The margin: El's kernels and the fixed-width ones round differently.
    constexpr unsigned precision = 512;
    const std::vector<std::string> out_txt_keys{
      "terminateReason", "primalObjective", "dualObjective"};
    const std::vector<std::string> files{"out.txt", "y.txt", "x_0.txt"};
    const auto read = [](const fs::path &path) {
      std::ifstream is(path);
      return std::string((std::istreambuf_iterator<char>(is)),
                         std::istreambuf_iterator<char>());
    };
    const auto run = [&](const std::string &name, const std::string &hooks) {
      Test_Util::Test_Case_Runner runner("sdpb/fixed_width/" + name);
      auto args = default_args;
      args["--precision"] = std::to_string(precision);
      Test_Util::Env_Guard env_guard({{"SDPB_TEST_HOOKS", hooks}});
      run_sdpb_set_out_ck_dirs(runner, args, 1);
      return std::make_pair(runner.output_dir / "out",
                            read(runner.stdout_path));
    };
    const auto [default_out, default_log] = run("default", "");
    REQUIRE(default_log.find("fixedWidthBilinear           = true")
            != std::string::npos);
    struct Hook
    {
      std::string name, hooks, shows;
    };
    for(const Hook &hook :
        {Hook{"no_fixed_width", "no_fixed_width",
              "fixedWidthBilinear           = false"},
         Hook{"fixed_width_limbs", "fixed_width_limbs=12",
              "fixedWidthLimbs              = 12"}})
      DYNAMIC_SECTION(hook.name)
      {
        const auto [out, log] = run(hook.name, hook.hooks);
        REQUIRE(log.find(hook.shows) != std::string::npos);
        Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(
          out, default_out, precision, precision - 128, files, out_txt_keys);
      }
  }

  SECTION("an unknown test hook stops the call")
  {
    Test_Util::Test_Case_Runner runner("sdpb/unknown_test_hook");
    auto args = default_args;
    Test_Util::Env_Guard env_guard({{"SDPB_TEST_HOOKS", "no_such_hook"}});
    run_sdpb_set_out_ck_dirs(runner, args, 1, 1,
                             "SDPB_TEST_HOOKS: unknown hook 'no_such_hook'");
  }

  SECTION("retired options")
  {
    INFO("Options whose methods are now the behaviour are accepted with the "
         "value the call uses (an old command line asks for what it gets), "
         "and refused with any other value.");
    SECTION("accepted")
    {
      Test_Util::Test_Case_Runner runner("sdpb/retired_options/accepted");
      auto args = default_args;
      for(const std::string name :
          {"--multimodularTrsm", "--qCholeskyNodeDiag", "--qCholeskyNodeFactor",
           "--qSolveCache", "--batchCrt", "--batchResidues",
           "--residuesNoClear", "--residuesStarVR", "--groupedSyrk",
           "--sparseB", "--stepLengthDouble"})
        args[name] = "";
      args["--multimodularCholeskyQ"] = "64";
      args["--qSolveRanks"] = "32";
      args["--stepLengthDoubleTol"] = "1e-10";
      run_sdpb_set_out_ck_dirs(runner, args, 1);
    }
    SECTION("refused")
    {
      Test_Util::Test_Case_Runner runner("sdpb/retired_options/refused");
      auto args = default_args;
      args["--multimodularCholeskyQ"] = "8";
      run_sdpb_set_out_ck_dirs(
        runner, args, 1, 1,
        "--multimodularCholeskyQ=8 is no longer an option");
    }
  }

  SECTION("sparseB")
  {
    INFO("B stored by its nonzeros (the behaviour; was --sparseB). Dense B "
         "is removed from sdpb; its outputs on these calls, written with "
         "SDPB_TEST_HOOKS=dense_B before its removal "
         "(test/data/sdpb/sparseB-dense), are the reference, bit for bit. If "
         "a deliberate change of the arithmetic changes them, rewrite them "
         "from a run of that change and say so in its commit.");
    const auto reference_dir
      = Test_Config::test_data_dir / "sdpb" / "sparseB-dense";
    // every key of out.txt but the runtime, at full precision
    const std::vector<std::string> out_txt_keys{
      "terminateReason", "primalObjective", "dualObjective",
      "dualityGap",      "primalError",     "dualError"};
    const std::vector<std::string> files_1d{"out.txt", "y.txt", "x_0.txt",
                                            "c_minus_By/c_minus_By.json"};
    // one rank, so that the comparison at full precision is deterministic
    const int np = 1;
    // hooks: SDPB_TEST_HOOKS for this run
    auto run = [&](const std::string &name, const std::string &hooks) {
      Test_Util::Test_Case_Runner runner("sdpb/sparseB/" + name);
      auto args = default_args;
      Test_Util::Env_Guard env_guard({{"SDPB_TEST_HOOKS", hooks}});
      run_sdpb_set_out_ck_dirs(runner, args, np);
      return runner.output_dir / "out";
    };
    for(const bool mm : {false, true})
      DYNAMIC_SECTION((mm ? "multimodular" : "El::Trsm"))
      {
        const std::string name = mm ? "mm" : "el";
        const auto out = run(name, mm ? "" : "el_trsm");
        Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(
          out, reference_dir / ("1d-" + name), 1024, 1024, files_1d,
          out_txt_keys);
      }
    SECTION("SDP with zeros in B, 4 ranks")
    {
      INFO("dfibo test SDP (21% of B is zero), 768 bits, 4 ranks, a fixed "
           "block layout (block_timings: block 0 costs 1000, the others 1, "
           "so block 0's group has several ranks and B's blocks are "
           "distributed) and --maxSharedMemory, 40 iterations: y, c - B y "
           "and out.txt are dense B's, to the working precision less 32 "
           "bits.");
      // The rule. The reference (dense B, 3759b9a7) was written
      // on one machine. A 4-rank call's last bits depend on the machine (MPI's
      // and BLAS's reduction order): on another cluster sparse B and dense B
      // are bit for bit equal to each other, and both differ from the
      // reference machine's by up to 2^-751 relative in y and c - B y and
      // 2^-760 in the primal objective. So the solution's values (the
      // objectives, the duality gap, y, c - B y) must agree with the
      // reference to a relative 2^-(precision - 32). The residuals
      // primalError and dualError are differences of terms of the
      // objectives' size (primalError is 5e-180 against a primal objective
      // of 2e50, and differs between the machines by 10% of itself, 2^-767
      // of the objective): they must agree to 2^-(precision - 32) times
      // max(1, |primalObjective|, |dualObjective|). A perturbed B (one
      // nonzero of block 0 changed by 2^-(precision / 2) of itself, the
      // section below) must move y by more than the tolerance. (This entry's
      // effect on y is damped: changed by 2^-704 it moved y by only 2^-745.8,
      // under the tolerance, on the reference machine; so the rule sees its errors above
      // about 2^-694.)
      constexpr unsigned precision = 768;
      constexpr unsigned tolerance_bits = precision - 32;
      const auto dfibo_sdp = Test_Config::test_data_dir / "end-to-end_tests"
                             / "dfibo-0-0-j=3-c=3.0000-d=3-s=6" / "output"
                             / "sdp";
      size_t num_blocks = 0;
      for(const auto &entry : fs::directory_iterator(dfibo_sdp))
        if(entry.path().filename().string().rfind("block_info_", 0) == 0)
          ++num_blocks;
      REQUIRE(num_blocks > 1);
      auto run_dfibo = [&](const std::string &name, const std::string &hooks,
                           const fs::path &sdp) {
        Test_Util::Test_Case_Runner runner("sdpb/sparseB/dfibo/" + name);
        Test_Util::Env_Guard env_guard({{"SDPB_TEST_HOOKS", hooks}});
        // the layout from a file, not from a timing run
        create_directories(runner.output_dir / "ck");
        {
          std::ofstream os(runner.output_dir / "ck" / "block_timings");
          for(size_t b = 0; b < num_blocks; ++b)
            os << (b == 0 ? 1000 : 1) << "\n";
        }
        Test_Util::Test_Case_Runner::Named_Args_Map args{
          {"--sdpDir", sdp.string()},
          {"--precision", std::to_string(precision)},
          {"--noFinalCheckpoint", ""},
          {"--maxIterations", "40"},
          {"--maxSharedMemory", "1G"},
          {"--initialMatrixScalePrimal", "1e10"},
          {"--initialMatrixScaleDual", "1e10"},
          {"--writeSolution", "x,y"}};
        run_sdpb_set_out_ck_dirs(runner, args, 4);
        return runner.output_dir / "out";
      };
      // the residuals' rule (above)
      auto require_residuals_close = [&](const fs::path &out,
                                         const fs::path &ref) {
        Float_Binary_Precision prec(precision, tolerance_bits);
        const Parse_Sdpb_Out_Txt a(out / "out.txt");
        const Parse_Sdpb_Out_Txt b(ref / "out.txt");
        Float scale(1);
        for(const std::string key : {"primalObjective", "dualObjective"})
          scale = std::max(scale, El::Abs(b.float_map.at(key)));
        const Float tolerance = (Float(1) >>= tolerance_bits) * scale;
        for(const std::string key : {"primalError", "dualError"})
          {
            const Float &got = a.float_map.at(key);
            const Float &want = b.float_map.at(key);
            CAPTURE(key);
            CAPTURE(got);
            CAPTURE(want);
            CAPTURE(tolerance);
            REQUIRE(El::Abs(got - want) < tolerance);
          }
      };
      for(const bool mm : {false, true})
        DYNAMIC_SECTION((mm ? "multimodular" : "El::Trsm"))
        {
          const std::string name = mm ? "mm" : "el";
          const auto out = run_dfibo(name, mm ? "" : "el_trsm", dfibo_sdp);
          const auto ref = reference_dir / ("dfibo-" + name);
          Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(
            out, ref, precision, tolerance_bits,
            {"out.txt", "y.txt", "c_minus_By/c_minus_By.json"},
            {"terminateReason", "primalObjective", "dualObjective",
             "dualityGap"});
          require_residuals_close(out, ref);
        }
      SECTION("a perturbed B fails the rule")
      {
        INFO("block 0's first nonzero B entry times 1 + 2^-(precision / "
             "2): y must differ from the reference by more than the "
             "tolerance.");
        Test_Util::Test_Case_Runner runner("sdpb/sparseB/dfibo/perturbed");
        const auto sdp = runner.output_dir / "sdp";
        fs::remove_all(sdp);
        create_directories(runner.output_dir);
        fs::copy(dfibo_sdp, sdp, fs::copy_options::recursive);
        {
          Float_Binary_Precision prec(precision, tolerance_bits);
          const auto block = sdp / "block_data_0.json";
          rapidjson::Document document;
          {
            std::ifstream is(block);
            rapidjson::IStreamWrapper wrapper(is);
            document.ParseStream(wrapper);
          }
          REQUIRE(document.IsObject());
          REQUIRE(document.HasMember("B"));
          bool done = false;
          for(auto &row : document["B"].GetArray())
            for(auto &entry : row.GetArray())
              if(!done && Float(entry.GetString()) != Float(0))
                {
                  Float x(entry.GetString());
                  x += x * (Float(1) >>= (precision / 2));
                  std::ostringstream os;
                  os.precision(precision * 0.30103 + 10);
                  os << x;
                  CAPTURE(entry.GetString());
                  CAPTURE(os.str());
                  REQUIRE(Float(os.str()) != Float(entry.GetString()));
                  entry.SetString(os.str().c_str(), os.str().size(),
                                  document.GetAllocator());
                  done = true;
                }
          REQUIRE(done);
          rapidjson::StringBuffer buffer;
          rapidjson::Writer<rapidjson::StringBuffer> writer(buffer);
          document.Accept(writer);
          std::ofstream os(block);
          os << buffer.GetString();
        }
        const auto out = run_dfibo("perturbed-mm", "", sdp);
        Float_Binary_Precision prec(precision, tolerance_bits);
        std::ifstream ia(out / "y.txt");
        std::ifstream ib(reference_dir / "dfibo-mm" / "y.txt");
        int ha, wa, hb, wb;
        ia >> ha >> wa;
        ib >> hb >> wb;
        REQUIRE(ha == hb);
        REQUIRE(wa == wb);
        Float max_relative(0);
        for(int i = 0; i < ha * wa; ++i)
          {
            Float a, b;
            ia >> a;
            ib >> b;
            REQUIRE(!ia.fail());
            REQUIRE(!ib.fail());
            if(a != b)
              max_relative = std::max(max_relative,
                                      El::Abs(a - b) / (El::Abs(a) + El::Abs(b)));
          }
        CAPTURE(max_relative);
        WARN("perturbed B: y's largest relative difference from the "
             "reference is 2^"
             << std::log2(static_cast<double>(max_relative))
             << ", the tolerance 2^-" << tolerance_bits);
        REQUIRE(max_relative >= (Float(1) >>= tolerance_bits));
      }
    }
    SECTION("SDPA input")
    {
      Test_Util::Test_Case_Runner runner("sdpb/sparseB/sdpa");
      auto args = default_args;
      args["--sdpDir"] = (Test_Config::test_data_dir / "end-to-end_tests"
                          / "sdpa" / "example1" / "input" / "example1.dat-s")
                           .string();
      args["--precision"] = "200";
      // B sparse and the multimodular kernels are the behaviour for PMP
      // input; SDPA input runs El's kernels with its own dense B. An old
      // command line's --sparseB is accepted (it asks for the behaviour).
      args["--sparseB"] = "";
      run_sdpb_set_out_ck_dirs(runner, args, np);
    }
  }

  SECTION("shared block solve")
  {
    INFO("The shared block solve (the L^-1 B solves of blocks on multi-rank "
         "grids shared among the node's ranks, and their residues for Q "
         "computed from the node window) gives the output files of a run "
         "without it (SDPB_TEST_HOOKS=no_shared_block_solve) bit for bit. "
         "dfibo test SDP, 768 bits, 4 ranks, the multimodular kernels, "
         "with Q's syrk grouped (the behaviour) and dense "
         "(SDPB_TEST_HOOKS=dense_syrk), a fixed block "
         "layout (block 0 costs 1000, the others 1, so block 0's group has "
         "several ranks and the other ranks help), a small multimodular "
         "base size so that the multimodular Cholesky and Trsm run on its "
         "small blocks, small claimed pieces, and two --maxSharedMemory "
         "limits: one that holds the syrk's input window at once and one "
         "that splits it.");
    const auto dfibo_sdp = Test_Config::test_data_dir / "end-to-end_tests"
                           / "dfibo-0-0-j=3-c=3.0000-d=3-s=6" / "output"
                           / "sdp";
    size_t num_blocks = 0;
    for(const auto &entry : fs::directory_iterator(dfibo_sdp))
      if(entry.path().filename().string().rfind("block_info_", 0) == 0)
        ++num_blocks;
    REQUIRE(num_blocks > 1);
    // small multimodular blocks; small pieces, so that every rank gets some
    const std::string chunks
      = "multimodular_base_size=4,multimodular_distributed_min=8,"
        "trsm_pool_chunk=3,trsm_pool_residue_chunk=2";
    auto run_dfibo = [&](const std::string &name,
                         const std::string &max_shared_memory,
                         const bool grouped, const bool pool) {
      Test_Util::Test_Case_Runner runner("sdpb/shared_block_solve/" + name);
      create_directories(runner.output_dir / "ck");
      {
        std::ofstream os(runner.output_dir / "ck" / "block_timings");
        for(size_t b = 0; b < num_blocks; ++b)
          os << (b == 0 ? 1000 : 1) << "\n";
      }
      Test_Util::Test_Case_Runner::Named_Args_Map args{
        {"--sdpDir", dfibo_sdp.string()},
        {"--precision", "768"},
        {"--noFinalCheckpoint", ""},
        {"--maxIterations", "20"},
        {"--maxSharedMemory", max_shared_memory},
        {"--initialMatrixScalePrimal", "1e10"},
        {"--initialMatrixScaleDual", "1e10"},
        {"--writeSolution", "x,y,X,Y"}};
      Test_Util::Env_Guard hooks(
        {{"SDPB_TEST_HOOKS", chunks + (grouped ? "" : ",dense_syrk")
                               + (pool ? "" : ",no_shared_block_solve")}});
      run_sdpb_set_out_ck_dirs(runner, args, 4);
      return runner.output_dir / "out";
    };
    for(const std::string memory : {"1G", "1M"})
      for(const bool grouped : {false, true})
        DYNAMIC_SECTION("--maxSharedMemory=" << memory
                                             << (grouped ? " grouped syrk"
                                                         : " dense syrk"))
        {
          const std::string name
            = memory + (grouped ? "/grouped" : "/dense");
          const auto out_plain
            = run_dfibo(name + "/plain", memory, grouped, false);
          const auto out_pool
            = run_dfibo(name + "/pool", memory, grouped, true);
          Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(out_pool, out_plain,
                                                         768, 768);
        }
  }

  SECTION("objectiveStop")
  {
    INFO("--dualObjectiveStop / --primalObjectiveStop on the 1d problem, "
         "whose optimum is 1.8402657631...: a stop below (above) the optimum "
         "ends the run early with a feasible dual (primal) objective past it; "
         "a stop beyond the optimum never fires.");
    auto read_out = [](const fs::path &out_dir) {
      std::map<std::string, std::string> values;
      std::ifstream is(out_dir / "out.txt");
      std::string line;
      while(std::getline(is, line))
        {
          auto eq = line.find(" = ");
          if(eq == std::string::npos)
            continue;
          auto key = line.substr(0, line.find_first_of(" ="));
          auto value = line.substr(eq + 3);
          if(!value.empty() && value.back() == ';')
            value.pop_back();
          values[key] = value;
        }
      return values;
    };
    auto run = [&](const std::string &name, const std::string &option,
                   const std::string &value) {
      Test_Util::Test_Case_Runner runner("sdpb/objectiveStop/" + name);
      auto args = default_args;
      if(!option.empty())
        args[option] = value;
      run_sdpb_set_out_ck_dirs(runner, args, 1);
      return read_out(runner.output_dir / "out");
    };
    const auto optimal = run("default", "", "");
    REQUIRE(optimal.at("terminateReason")
            == "\"found primal-dual optimal solution\"");
    const double primal_opt = std::stod(optimal.at("primalObjective"));
    const double dual_opt = std::stod(optimal.at("dualObjective"));

    SECTION("dual")
    {
      const auto out = run("dual", "--dualObjectiveStop", "1.0");
      REQUIRE(out.at("terminateReason")
              == "\"dual feasible with dualObjective above dualObjectiveStop\"");
      const double dual = std::stod(out.at("dualObjective"));
      REQUIRE(dual > 1.0);
      REQUIRE(dual <= primal_opt + 1e-12);
    }
    SECTION("primal")
    {
      const auto out = run("primal", "--primalObjectiveStop", "2.0");
      REQUIRE(out.at("terminateReason")
              == "\"primal feasible with primalObjective below "
                 "primalObjectiveStop\"");
      const double primal = std::stod(out.at("primalObjective"));
      REQUIRE(primal < 2.0);
      REQUIRE(primal >= dual_opt - 1e-12);
    }
    SECTION("beyond the optimum")
    {
      const auto out = run("beyond", "--dualObjectiveStop", "2.0");
      REQUIRE(out.at("terminateReason")
              == "\"found primal-dual optimal solution\"");
    }
  }

  SECTION("reconstructXYmu")
  {
    INFO("A text checkpoint with only x and y: refused without "
         "--reconstructXYmu; with it, X = sum_p A_p x_p, Y = mu X^{-1}, and "
         "the run reaches the same answer as a run from the start.");
    const int np = 1;
    // x and y of the first primal feasible iterate, as text. There
    // X = sum_p A_p x_p (to the primal error) is well inside the cone; an
    // earlier, primal infeasible x can give an indefinite sum.
    Test_Util::Test_Case_Runner runner_xy("sdpb/reconstructXYmu/xy");
    auto args_xy = default_args;
    args_xy["--findPrimalFeasible"] = "";
    args_xy["--writeSolution"] = "x,y";
    run_sdpb_set_out_ck_dirs(runner_xy, args_xy, np);
    const auto xy_dir = runner_xy.output_dir / "out";
    REQUIRE(fs::exists(xy_dir / "x_0.txt"));
    REQUIRE(!fs::exists(xy_dir / "X_matrix_0.txt"));

    Test_Util::Test_Case_Runner runner_full("sdpb/reconstructXYmu/full");
    auto args_full = default_args;
    run_sdpb_set_out_ck_dirs(runner_full, args_full, np);

    {
      INFO("without the option the checkpoint is refused");
      Test_Util::Test_Case_Runner runner("sdpb/reconstructXYmu/refused");
      auto args = default_args;
      args["--initialCheckpointDir"] = xy_dir.string();
      run_sdpb_set_out_ck_dirs(runner, args, np, 1,
                               "has no X_matrix/Y_matrix files");
    }
    {
      Test_Util::Test_Case_Runner runner("sdpb/reconstructXYmu/restart");
      auto args = default_args;
      args["--initialCheckpointDir"] = xy_dir.string();
      // about the mu of that iterate
      args["--reconstructXYmu"] = "1e15";
      run_sdpb_set_out_ck_dirs(runner, args, np);
      Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(
        runner.output_dir / "out", runner_full.output_dir / "out", 1024, 64,
        {"out.txt"}, {"terminateReason", "primalObjective", "dualObjective"});
      {
        INFO("The first iterate is the reconstructed one: X = sum_p A_p x_p "
             "(primal residue P-err ~ 0) and mu = Tr(XY)/dim = 1e15.");
        std::ifstream is(runner.output_dir / "out" / "iterations.json");
        rapidjson::IStreamWrapper wrapper(is);
        rapidjson::Document doc;
        doc.ParseStream(wrapper);
        REQUIRE(doc.IsArray());
        REQUIRE(doc.Size() > 0);
        const auto &first = doc[0];
        Float_Binary_Precision prec(1024, 1024);
        const El::BigFloat mu(first["mu"].GetString());
        const El::BigFloat P_err(first["P-err"].GetString());
        CAPTURE(mu);
        CAPTURE(P_err);
        REQUIRE(El::Abs(mu / El::BigFloat("1e15") - 1)
                < El::BigFloat("1e-200"));
        REQUIRE(P_err < El::BigFloat("1e-200"));
      }
    }
    {
      INFO("x, y and X/Y for some blocks only: refused");
      Test_Util::Test_Case_Runner runner_part("sdpb/reconstructXYmu/partial");
      auto args_part = default_args;
      args_part["--maxIterations"] = "2";
      args_part["--writeSolution"] = "x,y,X,Y";
      run_sdpb_set_out_ck_dirs(runner_part, args_part, np);
      const auto part_dir = runner_part.output_dir / "out";
      REQUIRE(fs::exists(part_dir / "Y_matrix_0.txt"));
      fs::remove(part_dir / "Y_matrix_0.txt");
      Test_Util::Test_Case_Runner runner("sdpb/reconstructXYmu/partial/run");
      auto args = default_args;
      args["--initialCheckpointDir"] = part_dir.string();
      run_sdpb_set_out_ck_dirs(runner, args, np, 1,
                               "for some blocks but not for others");
    }
    {
      INFO("SDPA input is refused");
      Test_Util::Test_Case_Runner runner("sdpb/reconstructXYmu/sdpa");
      auto args = default_args;
      args["--sdpDir"] = (Test_Config::test_data_dir / "end-to-end_tests"
                          / "sdpa" / "example1" / "input" / "example1.dat-s")
                           .string();
      args["--precision"] = "200";
      args["--reconstructXYmu"] = "1e-10";
      run_sdpb_set_out_ck_dirs(runner, args, np, 1, "not for SDPA input");
    }
  }

  SECTION("no block map: costs from block sizes, no timing run")
  {
    INFO("a call on several ranks with no block map (none in the "
         "checkpoint folder or the SDP) "
         "distributes the blocks by the size map's costs s N (N + 2 s) / 1000 "
         "(s = the Schur block size, N = the dual dimension, at least 1), "
         "computed here from block_info_*.json and objectives.json, writes "
         "them to ck/block_timings and does not time 2 iterations; two such "
         "calls are bit-identical. Control: with the map given it says "
         "nothing about block sizes and gives the same output. dfibo SDP, "
         "4 ranks.");
    const auto dfibo_sdp = Test_Config::test_data_dir / "end-to-end_tests"
                           / "dfibo-0-0-j=3-c=3.0000-d=3-s=6" / "output"
                           / "sdp";
    const auto read = [](const fs::path &path) {
      std::ifstream is(path);
      REQUIRE(is.good());
      return std::string(std::istreambuf_iterator<char>(is), {});
    };
    const auto json = [&](const fs::path &path) {
      rapidjson::Document d;
      d.Parse(read(path).c_str());
      REQUIRE(!d.HasParseError());
      return d;
    };
    const size_t N = json(dfibo_sdp / "objectives.json")["b"].Size();
    std::string expected;
    size_t num_blocks = 0;
    for(;; ++num_blocks)
      {
        const auto info = dfibo_sdp / ("block_info_"
                                       + std::to_string(num_blocks) + ".json");
        if(!fs::exists(info))
          break;
        const auto d = json(info);
        const size_t dim = d["dim"].GetUint64();
        const size_t s = d["num_points"].GetUint64() * dim * (dim + 1) / 2;
        expected += std::to_string(
                      std::max<size_t>(1, s * N * (N + 2 * s) / 1000))
                    + "\n";
      }
    CAPTURE(N, num_blocks, expected);
    REQUIRE(N > 1);
    REQUIRE(num_blocks > 4);
    const auto call = [&](const std::string &name,
                          const std::optional<fs::path> &map) {
      Test_Util::Test_Case_Runner runner("sdpb/sizeMap/" + name);
      Test_Util::Test_Case_Runner::Named_Args_Map args{
        {"--sdpDir", dfibo_sdp.string()},
        {"--precision", "768"},
        {"--noFinalCheckpoint", ""},
        {"--maxIterations", "6"},
        {"--initialMatrixScalePrimal", "1e10"},
        {"--initialMatrixScaleDual", "1e10"},
        {"--writeSolution", "x,y"}};
      if(map)
        {
          // the map given in the call's checkpoint folder
          create_directories(runner.output_dir / "ck");
          fs::copy_file(*map, runner.output_dir / "ck" / "block_timings",
                        fs::copy_options::overwrite_existing);
        }
      run_sdpb_set_out_ck_dirs(runner, args, 4);
      // (a runner can't be copied)
      struct
      {
        fs::path output_dir, stdout_path;
      } result{runner.output_dir, runner.stdout_path};
      return result;
    };
    const auto a = call("a", std::nullopt);
    const auto b = call("b", std::nullopt);
    for(const auto *r : {&a, &b})
      {
        CAPTURE(r->output_dir);
        REQUIRE(read(r->output_dir / "ck" / "block_timings") == expected);
        const auto log = read(r->stdout_path);
        REQUIRE(log.find("blocks distributed by their sizes")
                != std::string::npos);
        REQUIRE(log.find("timing run") == std::string::npos);
      }
    Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(
      a.output_dir / "out", b.output_dir / "out", 768, 768);
    const auto given = call("given", a.output_dir / "ck" / "block_timings");
    REQUIRE(read(given.stdout_path).find("blocks distributed by their sizes")
            == std::string::npos);
    REQUIRE(read(given.output_dir / "ck" / "block_timings") == expected);
    Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(
      given.output_dir / "out", a.output_dir / "out", 768, 768);
  }

  SECTION("errorFloorFactor")
  {
    INFO("--errorFloorFactor K on the 1d problem at 128 bits with "
         "error thresholds of 1e-60, below the arithmetic's floor there "
         "(P-err and D-err stay at 1e-39 to 1e-38, 2^-128 = 2.9e-39 times "
         "scales of order 1). With K = 0 the iterate can never count "
         "as feasible, so the call can't end optimal (maxIterations); with "
         "K = 1e3 it ends optimal at the exact optimum (sqrt(145) - 1) / 6 "
         "= 1.84026576313204926..., and iterations.json carries the scales. "
         "Without the option (auto) a call below 1024 bits has "
         "K = 1e3, the same call as with it; K = 0 is the floor off.");
    auto read_out = [](const fs::path &out_dir) {
      std::map<std::string, std::string> values;
      std::ifstream is(out_dir / "out.txt");
      std::string line;
      while(std::getline(is, line))
        {
          auto eq = line.find(" = ");
          if(eq == std::string::npos)
            continue;
          auto key = line.substr(0, line.find_first_of(" ="));
          auto value = line.substr(eq + 3);
          if(!value.empty() && value.back() == ';')
            value.pop_back();
          values[key] = value;
        }
      return values;
    };
    // iterations.json row by row, every field but the times (total_time,
    // iter_time), which differ between any two runs
    auto without_times = [](const std::string &iterations) {
      rapidjson::Document doc;
      doc.Parse(iterations.c_str());
      REQUIRE(doc.IsArray());
      std::vector<std::map<std::string, std::string>> result;
      for(const auto &row : doc.GetArray())
        {
          std::map<std::string, std::string> fields;
          for(const auto &m : row.GetObject())
            {
              const std::string k = m.name.GetString();
              if(k == "total_time" || k == "iter_time")
                continue;
              rapidjson::StringBuffer buffer;
              rapidjson::Writer<rapidjson::StringBuffer> writer(buffer);
              m.value.Accept(writer);
              fields[k] = buffer.GetString();
            }
          result.push_back(fields);
        }
      return result;
    };
    auto run = [&](const std::string &name, const std::string &factor) {
      Test_Util::Test_Case_Runner runner("sdpb/errorFloorFactor/" + name);
      auto args = default_args;
      args["--precision"] = "128";
      args["--primalErrorThreshold"] = "1e-60";
      args["--dualErrorThreshold"] = "1e-60";
      args["--dualityGapThreshold"] = "1e-15";
      // from SDPB's default start (1e20) the call breaks down at 128 bits;
      // from 10 the gap passes 1e-15 by row 36 and Cholesky fails at row 44
      args["--initialMatrixScalePrimal"] = "10";
      args["--initialMatrixScaleDual"] = "10";
      args["--maxIterations"] = "38";
      if(!factor.empty())
        args["--errorFloorFactor"] = factor;
      run_sdpb_set_out_ck_dirs(runner, args, 1);
      std::ifstream is(runner.output_dir / "out" / "iterations.json");
      const std::string iterations((std::istreambuf_iterator<char>(is)),
                                   std::istreambuf_iterator<char>());
      return std::make_pair(read_out(runner.output_dir / "out"), iterations);
    };
    const auto [off, off_iterations] = run("off", "0");
    CAPTURE(off.at("terminateReason"));
    REQUIRE(off.at("terminateReason")
            != "\"found primal-dual optimal solution\"");
    REQUIRE(off_iterations.find("P-scale") == std::string::npos);

    const auto [on, on_iterations] = run("on", "1e3");
    REQUIRE(on.at("terminateReason")
            == "\"found primal-dual optimal solution\"");
    const double optimum = (std::sqrt(145.0) - 1) / 6; // y* of the 1d problem
    REQUIRE(std::abs(std::stod(on.at("primalObjective")) - optimum)
            < 1e-13);
    REQUIRE(std::abs(std::stod(on.at("dualObjective")) - optimum) < 1e-13);
    REQUIRE(on_iterations.find("\"P-scale\"") != std::string::npos);
    REQUIRE(on_iterations.find("\"p-scale\"") != std::string::npos);
    REQUIRE(on_iterations.find("\"D-scale\"") != std::string::npos);

    const auto [automatic, auto_iterations] = run("auto", "");
    REQUIRE(automatic.at("terminateReason") == on.at("terminateReason"));
    REQUIRE(automatic.at("primalObjective") == on.at("primalObjective"));
    REQUIRE(automatic.at("dualObjective") == on.at("dualObjective"));
    REQUIRE(without_times(auto_iterations) == without_times(on_iterations));

    // The default (not given) is for objective calls only.
    // The same SDP with b = 0 (a feasibility call):
    // auto is the floor off, row for row (all but the times); an explicit 1e3 still applies.
    const Test_Util::Test_Case_Runner sdp_runner(
      "sdpb/errorFloorFactor/sdp-b0");
    const auto feas_sdp = sdp_runner.output_dir / "sdp";
    fs::create_directories(feas_sdp);
    for(const auto &e : fs::directory_iterator(sdp_path))
      if(e.path().filename() != "objectives.json")
        fs::copy_file(e.path(), feas_sdp / e.path().filename(),
                      fs::copy_options::overwrite_existing);
    {
      std::ofstream os(feas_sdp / "objectives.json");
      os << "{\n  \"constant\": \"0\",\n  \"b\":\n  [\n    \"0\"\n  ]\n}\n";
    }
    const auto run_b0 = [&](const std::string &name,
                            const std::string &factor) {
      Test_Util::Test_Case_Runner runner("sdpb/errorFloorFactor/" + name);
      auto args = default_args;
      args["--sdpDir"] = feas_sdp.string();
      args["--precision"] = "128";
      args["--primalErrorThreshold"] = "1e-60";
      args["--dualErrorThreshold"] = "1e-60";
      args["--initialMatrixScalePrimal"] = "10";
      args["--initialMatrixScaleDual"] = "10";
      args["--maxIterations"] = "10";
      if(!factor.empty())
        args["--errorFloorFactor"] = factor;
      run_sdpb_set_out_ck_dirs(runner, args, 1);
      std::ifstream is(runner.output_dir / "out" / "iterations.json");
      const std::string iterations((std::istreambuf_iterator<char>(is)),
                                   std::istreambuf_iterator<char>());
      return std::make_pair(read_out(runner.output_dir / "out"), iterations);
    };
    const auto [b0_off, b0_off_iterations] = run_b0("b0-off", "0");
    const auto [b0_auto, b0_auto_iterations] = run_b0("b0-auto", "");
    const auto [b0_on, b0_on_iterations] = run_b0("b0-on", "1e3");
    REQUIRE(!b0_off_iterations.empty());
    REQUIRE(b0_off_iterations.find("P-scale") == std::string::npos);
    REQUIRE(without_times(b0_auto_iterations)
            == without_times(b0_off_iterations));
    REQUIRE(b0_auto.at("terminateReason") == b0_off.at("terminateReason"));
    REQUIRE(b0_on_iterations.find("\"P-scale\"") != std::string::npos);
  }

  SECTION("precision fallback")
  {
    INFO("a failed Cholesky decomposition ends the call cleanly "
         "(exit code 3, terminateReason 'precision fallback requested', "
         "<checkpointDir>/fallback/fallback.json and the failing row's "
         "iterate), and sdpb_fallback resumes it at the next rung of a "
         "precision ladder. No test hook: SDPB's SingletScalar_cT nmax6 "
         "test SDP with the end-to-end settings fails Cholesky of a Schur "
         "block at 128 bits (row 33 or so, by block map) and at 64 bits (row "
         "19), and passes at 256 bits "
         "(768-bit reference out.txt).");
    const auto toy = Test_Config::test_data_dir / "end-to-end_tests"
                     / "SingletScalar_cT_test_nmax6" / "primal_dual_optimal"
                     / "output";
    const Test_Util::Test_Case_Runner::Named_Args_Map toy_args{
      {"--sdpDir", (toy / "sdp").string()},
      {"--noFinalCheckpoint", ""},
      {"--dualityGapThreshold", "1.0e-30"},
      {"--primalErrorThreshold", "1.0e-30"},
      {"--dualErrorThreshold", "1.0e-30"},
      {"--initialMatrixScalePrimal", "1.0e20"},
      {"--initialMatrixScaleDual", "1.0e20"},
      {"--feasibleCenteringParameter", "0.1"},
      {"--infeasibleCenteringParameter", "0.3"},
      {"--stepLengthReduction", "0.7"},
      {"--maxComplementarity", "1.0e100"},
      {"--maxIterations", "1000"},
      {"--procGranularity", "1"},
      {"--writeSolution", "y"},
    };
    const auto read_file = [](const fs::path &path) {
      std::ifstream is(path);
      return std::string(std::istreambuf_iterator<char>(is), {});
    };
    // out.txt without its runtime line
    const auto out_txt = [&](const fs::path &out_dir) {
      std::istringstream is(read_file(out_dir / "out.txt"));
      std::string text;
      for(std::string line; std::getline(is, line);)
        if(line.rfind("Solver runtime", 0) != 0)
          text += line + "\n";
      return text;
    };
    const auto out_value = [&](const fs::path &out_dir,
                               const std::string &key) {
      std::istringstream is(read_file(out_dir / "out.txt"));
      for(std::string line; std::getline(is, line);)
        if(line.rfind(key, 0) == 0)
          {
            auto v = line.substr(line.find('=') + 1);
            v.erase(0, v.find_first_not_of(" \""));
            v.erase(v.find_last_not_of(" \";") + 1);
            return v;
          }
      return std::string();
    };
    const std::string optimal = "found primal-dual optimal solution";
    // sdpb_fallback --ladder LADDER -- mpirun -n 2 sdpb ARGS
    auto driver = [&](const Test_Util::Test_Case_Runner &runner,
                      const std::string &ladder,
                      int required_exit_code = 0,
                      const Test_Util::Test_Case_Runner::Named_Args_Map
                        &extra = {}) {
      auto args = toy_args;
      for(const auto &[k, v] : extra)
        args[k] = v;
      args["--checkpointDir"] = (runner.output_dir / "ck").string();
      args["--outDir"] = (runner.output_dir / "out").string();
      Command command(Test_Config::program("sdpb_fallback"),
                      std::vector<std::string>{"--ladder", ladder, "--"});
      command += Test_Config::mpirun;
      command += std::vector<std::string>{"-n", "2"};
      command += Command(Test_Config::program("sdpb"), args);
      runner.run(command, required_exit_code);
    };

    SECTION("resumed at the next rung")
    {
      Test_Util::Test_Case_Runner runner("sdpb/precision_fallback/resume");
      driver(runner, "128,256");
      const auto out = runner.output_dir / "out";
      const auto dir = runner.output_dir / "ck.fallback";
      // rung 1: sdpb alone requested the fallback, with exit code 3
      const auto summary = read_file(dir / "summary.txt");
      CAPTURE(summary);
      REQUIRE(summary.find("rung 1: 128 bits, rc 3,") != std::string::npos);
      REQUIRE(summary.find("fallback: cholesky_schur at row ")
              != std::string::npos);
      const auto line = read_file(dir / "rung-1-128" / "fallback.json");
      CAPTURE(line);
      REQUIRE(line.find("\"reason\": \"cholesky_schur\"") != std::string::npos);
      REQUIRE(line.find("\"precision\": 128") != std::string::npos);
      REQUIRE(line.find("\"resumable\": true") != std::string::npos);
      // its iterate, every digit, is what rung 2 resumed from (from ck/,
      // which after the call is rung 2's: rung 1's is ck.fallback-1-128)
      const auto iterate = runner.output_dir / "ck" / "fallback" / "iterate";
      const auto moved
        = runner.output_dir / "ck.fallback-1-128" / "fallback" / "iterate";
      REQUIRE(fs::exists(moved / "y.txt"));
      REQUIRE(fs::exists(moved / "DONE"));
      REQUIRE(read_file(dir / "rung-2-256" / "cmd.txt")
                .find("--initialCheckpointDir " + iterate.string())
              != std::string::npos);
      REQUIRE(!fs::exists(runner.output_dir / "ck" / "fallback"));
      REQUIRE(!fs::exists(runner.output_dir / "ck.fallback-2-256"));
      REQUIRE(fs::exists(runner.output_dir / "ck" / "block_timings"));
      REQUIRE(out_value(out, "precision") == "256");
      // rung 2 ends optimal, reported
      REQUIRE(out_value(out, "terminateReason") == optimal);
      REQUIRE(out_value(out, "fallbacks") == "1");
      const auto log = read_file(out / "fallbacks.log");
      CAPTURE(log);
      REQUIRE(log.find("128 bits: cholesky_schur at row ") != std::string::npos);
      REQUIRE(log.find("resumed at 256 bits") != std::string::npos);
      // with the reference's objectives (768 bits; the gap is 1e-30)
      Float_Binary_Precision prec(768, 768);
      for(const std::string key : {"primalObjective", "dualObjective"})
        {
          const El::BigFloat ref(out_value(toy / "out", key));
          const El::BigFloat got(out_value(out, key));
          CAPTURE(key);
          CAPTURE(got);
          CAPTURE(ref);
          REQUIRE(El::Abs(got / ref - 1) < El::BigFloat("1e-28"));
        }
    }

    SECTION("rung SDP written on first use")
    {
      INFO("the SDP is written at 128 "
           "bits, the bottom rung. A binary SDP loads at its precision or "
           "below, so rung 1 (128) reads it, fails Cholesky of a Schur block "
           "and requests a fallback; rung 2 (256) lies above the SDP's "
           "precision, so sdpb_fallback writes its own SDP, <sdp>.rung-256, "
           "from <sdp>/control.json at 256 bits with the pmp2sdp beside sdpb "
           "and the same launch line, resumes on it, and removes it once "
           "SDPB has answered. The answer is the answer of a call started at "
           "256 bits on an SDP written at 256.");
      Test_Util::Test_Case_Runner runner("sdpb/precision_fallback/rung_sdp");
      const auto input = toy.parent_path() / "input" / "pmp.nsv";
      const auto sdp = runner.output_dir / "sdp";
      const fs::path rung_sdp = sdp.string() + ".rung-256";
      runner.create_nested("pmp2sdp_128")
        .mpi_run({Test_Config::program("pmp2sdp"),
                  {{"--precision", "128"},
                   {"--input", input.string()},
                   {"--output", sdp.string()}}},
                 2);
      driver(runner, "128,256", 0, {{"--sdpDir", sdp.string()}});
      const auto out = runner.output_dir / "out";
      const auto dir = runner.output_dir / "ck.fallback";
      const auto summary = read_file(dir / "summary.txt");
      CAPTURE(summary);
      REQUIRE(summary.find("rung 1: 128 bits, rc 3,") != std::string::npos);
      REQUIRE(summary.find("rung SDP: 256 bits, " + rung_sdp.string()
                           + ", written in ")
              != std::string::npos);
      REQUIRE(read_file(dir / "rung-1-128" / "cmd.txt")
                .find("--sdpDir " + sdp.string() + " ")
              != std::string::npos);
      REQUIRE(read_file(dir / "rung-2-256" / "cmd.txt")
                .find("--sdpDir " + rung_sdp.string() + " ")
              != std::string::npos);
      // removed once SDPB answered; the call's own SDP stays
      REQUIRE(!fs::exists(rung_sdp));
      REQUIRE(fs::exists(sdp / "control.json"));
      REQUIRE(out_value(out, "terminateReason") == optimal);
      REQUIRE(out_value(out, "precision") == "256");
      REQUIRE(out_value(out, "fallbacks") == "1");
      // the same call started at the rung, on an SDP written at 256
      Test_Util::Test_Case_Runner at_rung = runner.create_nested("at_rung");
      const auto sdp256 = at_rung.output_dir / "sdp";
      at_rung.create_nested("pmp2sdp_256")
        .mpi_run({Test_Config::program("pmp2sdp"),
                  {{"--precision", "256"},
                   {"--input", input.string()},
                   {"--output", sdp256.string()}}},
                 2);
      driver(at_rung, "256", 0, {{"--sdpDir", sdp256.string()}});
      const auto out256 = at_rung.output_dir / "out";
      REQUIRE(out_value(out256, "terminateReason") == optimal);
      REQUIRE(read_file(at_rung.output_dir / "ck.fallback" / "summary.txt")
                .find("rung SDP") == std::string::npos);
      // The converse: both rungs share one 256-bit binary SDP. Reading its
      // records at 128 bits must produce a genuine, resumable Cholesky failure.
      const auto shared = runner.create_nested("shared_sdp");
      driver(shared, "128,256", 0, {{"--sdpDir", sdp256.string()}});
      const auto shared_log = read_file(shared.output_dir / "ck.fallback" / "summary.txt");
      REQUIRE(shared_log.find("rung 1: 128 bits, rc 3,") != std::string::npos);
      REQUIRE(shared_log.find("rung SDP") == std::string::npos);
      const auto shared_out = shared.output_dir / "out";
      REQUIRE(out_value(shared_out, "terminateReason") == optimal);
      REQUIRE(out_value(shared_out, "fallbacks") == "1");

      Float_Binary_Precision prec(768, 768);
      for(const std::string key : {"primalObjective", "dualObjective"})
        {
          const El::BigFloat ref(out_value(toy / "out", key));
          const El::BigFloat got(out_value(out, key));
          const El::BigFloat direct(out_value(out256, key));
          REQUIRE(El::Abs(El::BigFloat(out_value(shared_out, key)) / ref - 1)
                  < El::BigFloat("1e-28"));
          CAPTURE(key);
          CAPTURE(got);
          CAPTURE(direct);
          CAPTURE(ref);
          REQUIRE(El::Abs(got / direct - 1) < El::BigFloat("1e-28"));
          REQUIRE(El::Abs(got / ref - 1) < El::BigFloat("1e-28"));
        }
    }

    // The donor writes its iterate twice. Independently reading the text
    // checks the binary record width, sign, exponent and limbs of x, X, y, Y.
    auto check_restart = [&](int writer_bits, int reader_bits) {
      Test_Util::Test_Case_Runner runner(
        "sdpb/precision_fallback/checkpoint_" + std::to_string(writer_bits));
      const auto donor = runner.create_nested("donor");
      auto args = default_args;
      args.erase("--noFinalCheckpoint");
      args["--precision"] = std::to_string(writer_bits);
      args["--maxIterations"] = "3";
      args["--writeSolution"] = "x,y,X,Y";
      run_sdpb_set_out_ck_dirs(donor, args, 2);
      REQUIRE(fs::exists(donor.output_dir / "ck" / "checkpoint.json"));

      args["--precision"] = std::to_string(reader_bits);
      args["--maxIterations"] = "0";
      for(const auto &state : {"ck", "out"})
        {
          args["--initialCheckpointDir"] = (donor.output_dir / state).string();
          run_sdpb_set_out_ck_dirs(runner.create_nested(state), args, 2);
        }
      // Decimal output preserves at least min(writer, reader) bits up to
      // rounding. Compare the entire nontrivial state before a new step.
      std::vector<std::string> files{"x_0.txt", "y.txt", "X_matrix_0.txt",
                                     "X_matrix_1.txt", "Y_matrix_0.txt",
                                     "Y_matrix_1.txt"};
      Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(
        runner.output_dir / "ck" / "out", runner.output_dir / "out" / "out",
        768, std::min(writer_bits, reader_bits) - 16, files);
    };

    SECTION("binary checkpoint read at lower precision")
      check_restart(512, 384);

    SECTION("binary checkpoint read at higher precision")
      check_restart(384, 512);

    SECTION("bookkeeping (fake sdpb)")
    {
      INFO("test/sdpb_fallback_bookkeeping.sh on "
           "the built sdpb_fallback, with a fake sdpb (seconds): a dying rung "
           "is reported by its rc; after a fallback ck/ is the last rung's "
           "checkpoint and the first rung's is ck.fallback-1-<bits>; out.txt "
           "records the last rung's precision; a call starts at the rung its "
           "state records (checkpoint.json, a text state's out.txt), from a "
           "neighbour's state (--initialCheckpointDir) or its own "
           "--checkpointDir alike.");
      Test_Util::Test_Case_Runner runner(
        "sdpb/precision_fallback/bookkeeping");
      Test_Util::Env_Guard env_guard(
        {{"SDPB_FALLBACK", Test_Config::program("sdpb_fallback")}});
      runner.run(Command("/bin/bash", std::vector<std::string>{
                                   "test/sdpb_fallback_bookkeeping.sh"}));
    }

    SECTION("every rung fails")
    {
      Test_Util::Test_Case_Runner runner("sdpb/precision_fallback/stop");
      driver(runner, "64", 3);
      const auto dir = runner.output_dir / "ck.fallback";
      const auto log = read_file(dir / "fallbacks.log");
      CAPTURE(log);
      REQUIRE(log.find("restarted cold at the top rung, 64 bits")
              != std::string::npos);
      REQUIRE(log.find("the cold top rung failed too") != std::string::npos);
      REQUIRE(out_value(runner.output_dir / "out", "terminateReason")
              == "precision fallback requested");
    }

    SECTION("no fallback: the same output")
    {
      INFO("At 256 bits nothing fails: the call through the driver writes "
           "the same out.txt (but its runtime, and the driver's precision "
           "line) and y.txt as sdpb alone, and no fallback record.");
      Test_Util::Test_Case_Runner runner_plain(
        "sdpb/precision_fallback/plain");
      auto args = toy_args;
      args["--precision"] = "256";
      run_sdpb_set_out_ck_dirs(runner_plain, args);
      const auto out_plain = runner_plain.output_dir / "out";
      REQUIRE(out_value(out_plain, "terminateReason") == optimal);

      // the same block map (a different map would change the rounding)
      Test_Util::Test_Case_Runner runner("sdpb/precision_fallback/idle");
      fs::create_directories(runner.output_dir / "ck");
      fs::copy_file(runner_plain.output_dir / "ck" / "block_timings",
                    runner.output_dir / "ck" / "block_timings");
      driver(runner, "256,384");
      const auto out = runner.output_dir / "out";
      REQUIRE(out_txt(out) == out_txt(out_plain) + "precision       = 256;\n");
      REQUIRE(read_file(out / "y.txt") == read_file(out_plain / "y.txt"));
      REQUIRE(!fs::exists(out / "fallbacks.log"));
      REQUIRE(!fs::exists(runner.output_dir / "ck" / "fallback"));
      REQUIRE(read_file(runner.output_dir / "ck.fallback" / "fallbacks.log")
                .empty());
    }
  }

  SECTION("text iterate symmetrized on load")
  {
    INFO("a text iterate whose X/Y blocks have an "
         "asymmetric upper triangle loads as its lower triangle mirrored: "
         "resuming from it gives the same answer, bit for bit, as resuming "
         "from the symmetric original. (Without the mirror the corrupted "
         "entry enters the Schur complement and the answers differ.) "
         "The iterate is row 4's x, y, X, Y as text (--writeSolution).");
    Test_Util::Test_Case_Runner runner("sdpb/symload");
    auto args = default_args;
    args["--maxIterations"] = "4";
    args["--writeSolution"] = "x,y,X,Y";
    run_sdpb_set_out_ck_dirs(runner, args);
    const auto it = runner.output_dir / "out";
    REQUIRE(fs::exists(it / "Y_matrix_0.txt"));
    const auto asym = runner.output_dir / "iterate-asym";
    fs::create_directories(asym);
    int changed = 0;
    for(const auto &e : fs::directory_iterator(it))
      {
        const auto name = e.path().filename().string();
        // out/ also holds folders (c_minus_By/); the iterate is its files
        if(!fs::is_regular_file(e.path()))
          continue;
        if(name.rfind("X_matrix_", 0) != 0 && name.rfind("Y_matrix_", 0) != 0)
          {
            fs::copy_file(e.path(), asym / name);
            continue;
          }
        std::ifstream is(e.path());
        std::vector<std::string> tokens;
        for(std::string t; is >> t;)
          tokens.push_back(t);
        const size_t n = std::stoul(tokens.at(0));
        // entry (0,1), upper triangle: row-major, after "height width"
        if(n >= 2 && tokens.size() == 2 + n * n)
          {
            tokens[3] = "0.123456789";
            ++changed;
          }
        std::ofstream os(asym / name);
        os << tokens[0] << " " << tokens[1] << "\n";
        for(size_t k = 2; k < tokens.size(); ++k)
          os << tokens[k] << "\n";
      }
    REQUIRE(changed > 0);
    const auto read_all = [](const fs::path &path) {
      std::ifstream is(path);
      return std::string(std::istreambuf_iterator<char>(is), {});
    };
    auto resume = [&](const std::string &name, const fs::path &init) {
      Test_Util::Test_Case_Runner r("sdpb/symload/" + name);
      auto a = default_args;
      a["--initialCheckpointDir"] = init.string();
      a["--writeSolution"] = "y";
      run_sdpb_set_out_ck_dirs(r, a);
      return r.output_dir / "out";
    };
    const auto out_sym = resume("sym", it);
    const auto out_asym = resume("asym", asym);
    REQUIRE(read_all(out_sym / "out.txt")
              .find("found primal-dual optimal solution")
            != std::string::npos);
    REQUIRE(read_all(out_asym / "y.txt") == read_all(out_sym / "y.txt"));
    Test_Util::REQUIRE_Equal::diff_sdpb_output_dir(
      out_asym, out_sym, 1024, 1024, {"y.txt"},
      {"terminateReason", "primalObjective", "dualObjective"});
  }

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
          INFO("Then SDPB should create ck.profiling/profiling.* for the "
               "run, and nothing else: there is no timing run, "
               "whose profile was ck.profiling.1/.");
          REQUIRE(!fs::exists(runner.output_dir / "ck.profiling.1"));
          REQUIRE(fs::exists(runner.output_dir / "ck.profiling.0"));
          for(const std::string dir_suffix : {""})
            for(const size_t rank : {0, 1})
              {
                auto profiling_path = runner.output_dir
                                      / ("ck.profiling" + dir_suffix)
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
        {
          REQUIRE(fs::file_size(runner.output_dir / "ck/block_timings") > 0);
        }
      }
    }

    for(std::string name :
        {"out.txt", "x_0.txt", "y.txt", "X_matrix_0.txt", "Y_matrix_0.txt"})
      {
        DYNAMIC_SECTION(name)
        {
          Test_Util::Test_Case_Runner runner("sdpb/io_tests/" + name);
          auto args = default_args;
          args["--maxIterations"] = "1";
          args["--writeSolution"] = "x,y,X,Y";

          create_readonly(runner.output_dir / "out" / name);
          std::string expected_error
            = name == "out.txt" ? "Cannot write to" : "Error when writing to";

          run_sdpb_set_out_ck_dirs(runner, args, num_procs, 1, expected_error);
        }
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
        std::ofstream os(args["--checkpointDir"] + "/checkpoint_2_2");
        os << "any bytes to checkpoint_2_2";
        const Test_Util::Test_Case_Runner runner_extra_ck_file
          = runner.create_nested("extra_ck_file");
        runner_extra_ck_file.mpi_run({Test_Config::program("sdpb"), args},
                                     num_procs, 1,
                                     "unexpected checkpoint file");
      }

      {
        INFO("Remove checkpoint file for rank=1 => loading error");
        fs::remove(args["--checkpointDir"] + "/checkpoint_2_1");
        const Test_Util::Test_Case_Runner runner_missing_ck_file
          = runner.create_nested("missing_ck_file");
        runner_missing_ck_file.mpi_run({Test_Config::program("sdpb"), args},
                                       num_procs, 1,
                                       "Cannot find checkpoint file");
      }

      INFO("now use outDir as checkpoint, "
           "remove read permissions => fail to read");
      args["--checkpointDir"] = args["--outDir"];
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
      args["--checkpointDir"] = args["--outDir"];
      const Test_Util::Test_Case_Runner runner_corrupt
        = runner.create_nested("read_corrupt");
      runner_corrupt.mpi_run({Test_Config::program("sdpb"), args}, num_procs,
                             1, "Corrupted data in file");
    }
  }
}

TEST_CASE("sdpb_encoding_start_scale")
{
  INFO("pmp2sdp --encodingPoints writes SDPB's start scale per "
       "block to control.json (initial_scale_log2); sdpb applies it on a cold "
       "start when the objective b != 0. It is not an option.");
  INFO("On the SingletScalar c_T test at nmax 6 (an OPE bound, b != 0).");
  const auto data = Test_Config::test_data_dir / "end-to-end_tests"
                    / "SingletScalar_cT_test_nmax6" / "primal_dual_optimal";
  const auto input = data / "input" / "pmp.nsv";
  Test_Util::Test_Case_Runner runner("sdpb_encoding_start_scale");
  const auto &dir = runner.output_dir;
  fs::create_directories(dir);
  const int np = 2;

  auto read = [](const fs::path &path) {
    std::ifstream is(path, std::ios::binary);
    REQUIRE(is.good());
    return std::string(std::istreambuf_iterator<char>(is), {});
  };
  auto pmp2sdp = [&](const std::string &name, const fs::path &pmp,
                     const std::vector<std::pair<std::string, std::string>>
                       &extra) {
    Test_Util::Test_Case_Runner::Named_Args_Map args{
      {"--input", pmp.string()},
      {"--output", (dir / name).string()},
      {"--precision", "768"},
      {"--outputFormat", "json"}};
    for(const auto &[k, v] : extra)
      args[k] = v;
    runner.create_nested("pmp2sdp_" + name)
      .mpi_run({Test_Config::program("pmp2sdp"), args}, np);
    return dir / name;
  };
  const std::vector<std::pair<std::string, std::string>> two_set{
    {"--encodingPoints", "functionalMatched"}};
  const auto sdp_def = pmp2sdp("sdp_def", input, {});
  const auto sdp_ts = pmp2sdp("sdp_ts", input, two_set);

  auto control = [&](const fs::path &sdp) {
    rapidjson::Document doc;
    doc.Parse(read(sdp / "control.json").c_str());
    REQUIRE(doc.IsObject());
    return doc;
  };
  // The SDP with no start scale: a copy with initial_scale_log2 removed
  // from control.json (every other file the same), so SDPB starts it at
  // X = Omega_p 1, Y = Omega_d 1.
  auto strip = [&](const fs::path &sdp, const std::string &name) {
    const auto copy = dir / name;
    fs::remove_all(copy);
    fs::copy(sdp, copy, fs::copy_options::recursive);
    auto doc = control(sdp);
    REQUIRE(doc.HasMember("initial_scale_log2"));
    doc.RemoveMember("initial_scale_log2");
    rapidjson::StringBuffer buffer;
    rapidjson::Writer<rapidjson::StringBuffer> writer(buffer);
    doc.Accept(writer);
    std::ofstream(copy / "control.json") << buffer.GetString() << "\n";
    REQUIRE(!control(copy).HasMember("initial_scale_log2"));
    return copy;
  };
  {
    INFO("control.json: one integer a block in the two-set SDP, none in the "
         "default encoding's");
    const auto ts = control(sdp_ts);
    REQUIRE(ts.HasMember("initial_scale_log2"));
    const auto &e = ts["initial_scale_log2"];
    REQUIRE(e.IsArray());
    REQUIRE(e.Size() == ts["num_blocks"].GetUint());
    int64_t largest = 0;
    for(const auto &v : e.GetArray())
      {
        REQUIRE(v.IsInt64());
        largest = std::max<int64_t>(largest, std::abs(v.GetInt64()));
      }
    CAPTURE(largest);
    INFO("the two-set encoding moves the c_T problem's rows by many orders");
    REQUIRE(largest > 10);
    REQUIRE(!control(sdp_def).HasMember("initial_scale_log2"));
  }

  auto read_out = [&](const fs::path &out_dir) {
    std::map<std::string, std::string> values;
    std::ifstream is(out_dir / "out.txt");
    std::string line;
    while(std::getline(is, line))
      {
        auto eq = line.find(" = ");
        if(eq == std::string::npos)
          continue;
        auto key = line.substr(0, line.find_first_of(" ="));
        auto value = line.substr(eq + 3);
        if(!value.empty() && value.back() == ';')
          value.pop_back();
        values[key] = value;
      }
    return values;
  };
  // iterations.json, every field but the times, row by row
  auto rows = [&](const fs::path &out_dir) {
    rapidjson::Document doc;
    doc.Parse(read(out_dir / "iterations.json").c_str());
    REQUIRE(doc.IsArray());
    std::vector<std::map<std::string, std::string>> result;
    for(const auto &row : doc.GetArray())
      {
        std::map<std::string, std::string> fields;
        for(const auto &m : row.GetObject())
          {
            const std::string k = m.name.GetString();
            if(k == "total_time" || k == "iter_time")
              continue;
            fields[k] = m.value.IsString()   ? m.value.GetString()
                        : m.value.IsNumber() ? std::to_string(m.value.GetDouble())
                                             : std::string("?");
          }
        result.push_back(fields);
      }
    return result;
  };
  auto sdpb = [&](const std::string &name, const fs::path &sdp,
                  const std::vector<std::pair<std::string, std::string>>
                    &extra,
                  const int ranks = 2) {
    Test_Util::Test_Case_Runner::Named_Args_Map args{
      {"--sdpDir", sdp.string()},
      {"--precision", "768"},
      {"--noFinalCheckpoint", ""},
      {"--dualityGapThreshold", "1e-30"},
      {"--primalErrorThreshold", "1e-30"},
      {"--dualErrorThreshold", "1e-30"},
      {"--maxComplementarity", "1e100"},
      {"--maxIterations", "500"},
      {"--outDir", (dir / name / "out").string()},
      {"--checkpointDir", (dir / name / "ck").string()}};
    for(const auto &[k, v] : extra)
      args[k] = v;
    runner.create_nested("sdpb_" + name)
      .mpi_run({Test_Config::program("sdpb"), args}, ranks);
    return dir / name / "out";
  };
  auto log_of = [&](const std::string &name) {
    const auto nested = runner.create_nested("sdpb_" + name);
    std::string text;
    for(const auto &path : {nested.stdout_path, nested.stderr_path})
      if(fs::exists(path))
        text += read(path);
    return text;
  };
  const std::string optimal = "\"found primal-dual optimal solution\"";
  // the test's stored optimum (SDPB 2.5.1, default encoding)
  const auto reference = read_out(data / "output" / "out");
  const mpf_class reference_objective(reference.at("primalObjective"), 768);
  auto objective_error = [&](const std::map<std::string, std::string> &out) {
    mpf_class d(out.at("primalObjective"), 768);
    d -= reference_objective;
    const mpf_class a = abs(d);
    return a.get_d();
  };
  const std::vector<std::pair<std::string, std::string>> omega20{
    {"--initialMatrixScalePrimal", "1e20"},
    {"--initialMatrixScaleDual", "1e20"}};

  SECTION("derived start")
  {
    INFO("The two-set SDP at the default encoding's Omega 1e20 reaches the "
         "stored optimum, and its first row is not the one of the start as "
         "given (the derived start is applied: b != 0).");
    const auto out_ts = sdpb("ts", sdp_ts, omega20);
    const auto ts = read_out(out_ts);
    REQUIRE(ts.at("terminateReason") == optimal);
    REQUIRE(objective_error(ts) < 1e-25);
    auto three = omega20;
    three.emplace_back("--maxIterations", "3");
    const auto r_ts = rows(sdpb("ts3", sdp_ts, three, 1));
    const auto r_given = rows(sdpb("ts3_given", strip(sdp_ts, "sdp_ts_given"),
                                   three, 1));
    REQUIRE(r_ts.size() == 3);
    REQUIRE(r_given.size() == 3);
    REQUIRE(r_ts[0].at("P-err") != r_given[0].at("P-err"));
    REQUIRE(log_of("ts3").find("b != 0, so X_b = Omega_p 2^e_b")
            != std::string::npos);
  }

  SECTION("feasibility problem: the start as given")
  {
    INFO("A feasibility problem (b = 0) with initial_scale_log2 starts as "
         "given: its rows equal those of the same SDP without "
         "initial_scale_log2, field by field.");
    const auto allowed = Test_Config::test_data_dir / "end-to-end_tests"
                         / "SingletScalarAllowed_test_nmax6"
                         / "primal_feasible_jump" / "input" / "pmp.nsv";
    const auto sdp_feas = pmp2sdp("sdp_feas", allowed, two_set);
    auto five = omega20;
    five.emplace_back("--maxIterations", "5");
    // one rank, so that the comparison at full precision is deterministic
    const auto r_feas = rows(sdpb("feas", sdp_feas, five, 1));
    const auto r_given = rows(
      sdpb("feas_given", strip(sdp_feas, "sdp_feas_given"), five, 1));
    REQUIRE(r_feas.size() == 5);
    REQUIRE(r_feas == r_given);
    REQUIRE(log_of("feas").find("b = 0 (feasibility), so not applied")
            != std::string::npos);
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
