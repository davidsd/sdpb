#include "integration_tests/common.hxx"
#include "integration_tests/util/Parse_Sdpb_Out_Txt.hxx"

#include <boost/program_options/parsers.hpp>
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iterator>

namespace Sdpb
{
// Realistic end-to-end test for pmp2sdp + sdpb
// JSON input taken from  "SingletScalar_cT_test_nmax6" and
// "SingletScalarAllowed_test_nmax6"
// https://gitlab.com/davidsd/scalars-3d/-/blob/master/src/Projects/Scalars3d/SingletScalar2020.hs
// Test data is generated with SDPB 2.5.1 on Caltech cluster.
// Note that on different machines results can vary due to rounding errors,
// depending on GMP/MPFR version etc.

using namespace Test_Util;
using namespace Test_Util::REQUIRE_Equal;
using Named_Args_Map = Test_Case_Runner::Named_Args_Map;

namespace fs = std::filesystem;

namespace
{
// TODO deduplicate with sdpb/main.cxx
bool is_sdpa_file(fs::path sdp_path)
{
  if(sdp_path.extension() == ".gz")
    sdp_path.replace_extension();
  if(sdp_path.extension() == ".dat" || sdp_path.extension() == ".dat-s")
    return true;
  return false;
}

rapidjson::Document read_json(const fs::path &path)
{
  CAPTURE(path);
  std::ifstream file(path);
  REQUIRE(file.good());
  rapidjson::IStreamWrapper stream(file);
  rapidjson::Document doc;
  doc.ParseStream(stream);
  REQUIRE(!doc.HasParseError());
  return doc;
}

Float number(const rapidjson::Value &object, const char *key)
{
  REQUIRE(object.HasMember(key));
  REQUIRE(object[key].IsString());
  return Float(object[key].GetString());
}

// The search direction solves the linear equations of a full step, with all of
// its corrections. So a step of length s leaves 1 - s of their residues.
void check_residues(const fs::path &iterations, const int precision)
{
  const auto rows = read_json(iterations);
  REQUIRE(rows.IsArray());
  REQUIRE(!rows.Empty());
  Float_Binary_Precision float_precision(precision, precision / 2);
  // Below this there is only rounding
  const Float smallest
    = Float("1e-30")
      * std::max(number(rows[0], "P-err"), number(rows[0], "D-err"));
  for(rapidjson::SizeType i = 0; i + 1 < rows.Size(); ++i)
    for(const auto &[error, step] :
        std::vector<std::pair<const char *, const char *>>{
          {"P-err", "P-step"}, {"p-err", "P-step"}, {"D-err", "D-step"}})
      {
        // SDPA mode has no p-err
        if(!rows[i].HasMember(error))
          continue;
        const Float before = number(rows[i], error);
        if(before < smallest)
          continue;
        const int iteration = i + 1;
        CAPTURE(iteration, error);
        const Float expected = (1 - number(rows[i], step)) * before;
        REQUIRE(Abs(number(rows[i + 1], error) - expected)
                <= Float("1e-20") * before);
      }
}

// The reference is this solver's own, one process, with the arguments below. Its
// final objectives agree with those of SDPB with Elemental, which has no
// centrality correction and takes other steps.
// The step lengths and the correction come from doubles, so the iterations agree
// to about 13 digits. Compare the six columns
// before a restart moves the log.
void check_sdpa_solution(const fs::path &out, const fs::path &reference)
{
  const auto expected = read_json(reference);
  const auto actual = read_json(out / "iterations.json");
  REQUIRE(expected.IsObject());
  REQUIRE(expected.HasMember("iterations"));
  const auto &rows = expected["iterations"];
  REQUIRE(rows.IsArray());
  REQUIRE(actual.IsArray());
  REQUIRE(!rows.Empty());
  REQUIRE(actual.Size() == rows.Size());
  Float_Binary_Precision precision(200, 99);
  for(rapidjson::SizeType i = 0; i < rows.Size(); ++i)
    {
      const auto iteration = i + 1;
      CAPTURE(iteration);
      REQUIRE(actual[i].IsObject());
      REQUIRE(actual[i].HasMember("iteration"));
      REQUIRE(actual[i]["iteration"].IsUint());
      REQUIRE(actual[i]["iteration"].GetUint() == iteration);
      REQUIRE(rows[i].IsObject());
      for(const auto key :
          {"mu", "P-obj", "D-obj", "P-step", "D-step", "beta"})
        {
          CAPTURE(key);
          const auto a = number(actual[i], key);
          const auto b = number(rows[i], key);
          REQUIRE(Abs(a - b) <= Float("1e-12") * std::max(Abs(a), Abs(b)));
        }
    }
  // They agree much better than the iterations, since the gap is 1e-30
  const Parse_Sdpb_Out_Txt solution(out / "out.txt");
  for(const auto key : {"primalObjective", "dualObjective"})
    {
      CAPTURE(key);
      const auto b = number(expected, key);
      REQUIRE(Abs(solution.float_map.at(key) - b) < Float("1e-41"));
    }
}

struct End_To_End_Test
{
  std::string name;
  int num_procs = 6;
  int precision = 768;
  // Compare up to dualityGapThreshold = 1e-30 ~ 2^{-99.7}
  int diff_precision = 99;
  // Of the solution of a solve whose steps have only the digits that they need.
  // The equations hold up to the error thresholds, 1e-30, while entries of y
  // are as small as 1e-2.
  int reduced_diff_precision = 90;
  // Of its steps: sdpb accepts a direction with 24 correct bits.
  static constexpr int step_diff_precision = 24;
  Named_Args_Map pmp2sdp_args;
  std::vector<std::string> default_sdpb_args;
  std::vector<std::string> sdpb_out_filenames;
  std::vector<std::string> sdpb_out_txt_keys;
  bool check_sdp = true;
  bool check_sdp_normalization = true;
  bool run_sdpb_twice = false;
  std::vector<std::string> default_spectrum_args;

  explicit End_To_End_Test(std::string name) : name(std::move(name)) {}

  void run()
  {
    const auto data_dir
      = Test_Config::test_data_dir / "end-to-end_tests" / name;
    auto data_input_dir = data_dir / "input";
    auto data_output_dir = data_dir / "output";

    for(const auto &it : fs::directory_iterator(data_output_dir))
      {
        INFO("Check filenames in data_output_dir");
        CAPTURE(data_output_dir);
        auto filename = it.path().filename();
        CAPTURE(filename);
        if(!(filename == "sdp" || filename == "out"
             || filename == "spectrum.json" || filename == "iterations.json"
             || filename == "iterations.0.json"
             || filename == "iterations.1.json"))
          {
            FAIL("Unexpected file: " << it.path());
          }
      }

    std::string sdp_format;
    if(pmp2sdp_args.find("--outputFormat") != pmp2sdp_args.end())
      sdp_format = pmp2sdp_args.at("--outputFormat");
    auto format_description = sdp_format.empty() ? "default(bin)" : sdp_format;
    CAPTURE(sdp_format);
    CAPTURE(format_description);

    std::vector<fs::path> pmp_paths;
    for(const auto &it : fs::directory_iterator(data_input_dir))
      {
        if(is_regular_file(it.path()))
          pmp_paths.push_back(it.path());
      }
    REQUIRE(!pmp_paths.empty());

    for(const auto &pmp_path : pmp_paths)
      DYNAMIC_SECTION(pmp_path.filename().string())
      {
        std::string runner_name
          = "end-to-end_tests/" + name + "/" + pmp_path.filename().string();
        if(!sdp_format.empty())
          runner_name += "/format=" + sdp_format;
        Test_Case_Runner runner(runner_name);
        const auto &output_dir = runner.output_dir;

        std::string sdp_path;
        const bool is_sdpa = is_sdpa_file(pmp_path);
        if(is_sdpa)
          {
            // No need to run pmp2sdp, sdpb works directly with SDPA files
            sdp_path = pmp_path;
          }
        else
          {
            bool zip = pmp2sdp_args.find("--zip") != pmp2sdp_args.end();
            sdp_path = (output_dir / (zip ? "sdp.zip" : "sdp")).string();
            // pmp2sdp
            {
              INFO("run pmp2sdp");
              auto args = pmp2sdp_args;

              args.insert({{"--input", pmp_path.string()},
                           {"--output", sdp_path},
                           {"--precision", std::to_string(precision)}});

              runner.create_nested("pmp2sdp").mpi_run(
                {Test_Config::program("pmp2sdp"), args}, num_procs);

              if(check_sdp)
                {
                  // pmp2sdp runs with --precision=<precision>
                  // We check test output up to lower precision=<diff_precision>
                  // in order to neglect unimportant rounding errors
                  auto sdp_orig = data_output_dir / "sdp";
                  diff_sdp(sdp_path, sdp_orig, precision, diff_precision,
                           runner.create_nested("sdp.diff"),
                           check_sdp_normalization);
                }
            }
          }

        // sdpb. The reference was computed with full precision in each step
        {
          Named_Args_Map args{
            {"--searchDirectionPrecision", "full"},
            {"--precision", std::to_string(precision)},
            {"--sdpDir", sdp_path},
            {"--outDir", (output_dir / "out").string()},
            {"--checkpointDir", (output_dir / "ck").string()}};
          runner.create_nested("sdpb").mpi_run(
            {Test_Config::program("sdpb"), default_sdpb_args, args},
            num_procs);
          check_residues(output_dir / "out" / "iterations.json", precision);
          if(is_sdpa)
            check_sdpa_solution(output_dir / "out",
                                data_dir / "reference_iterations.json");
          if(run_sdpb_twice)
            {
              runner.create_nested("sdpb-2").mpi_run(
                {Test_Config::program("sdpb"), default_sdpb_args, args},
                num_procs);
            }

          // SDPA does not have (c - B.y)
          if(!is_sdpa)
            {
              // Read c,B,y and check that (c - B.y) equals to the vector written to c_minus_By/c_minus_By.json
              check_c_minus_By(sdp_path, output_dir / "out", precision,
                               diff_precision,
                               runner.create_nested("check_c_minus_By"));
            }
          // SDPB runs with --precision=<precision>
          // We check test output up to lower precision=<sdpb_output_diff_precision>
          // in order to neglect unimportant rounding errors
          diff_sdpb_output_dir(output_dir / "out", data_output_dir / "out",
                               precision, diff_precision, sdpb_out_filenames,
                               sdpb_out_txt_keys);
        }
        // sdpb as it runs without this option: the same number of steps to the
        // same end.
        if(!run_sdpb_twice)
          {
            const auto out_dir = output_dir / "reduced" / "out";
            Named_Args_Map args{
              {"--precision", std::to_string(precision)},
              {"--sdpDir", sdp_path},
              {"--outDir", out_dir.string()},
              {"--checkpointDir", (output_dir / "reduced" / "ck").string()}};
            runner.create_nested("sdpb-reduced")
              .mpi_run({Test_Config::program("sdpb"), default_sdpb_args, args},
                       num_procs);
            diff_sdpb_output_dir(out_dir, data_output_dir / "out", precision,
                                 reduced_diff_precision, sdpb_out_filenames,
                                 sdpb_out_txt_keys, step_diff_precision);
          }

        if(exists(data_output_dir / "spectrum.json"))
          {
            Named_Args_Map args{
              {"--pmpInfo", sdp_path + "/pmp_info.json"},
              {"--solution", (output_dir / "out").string()},
              // threshold and minEigenvalueRatio are set automatically to sqrt(dualityGap).
              // {"--threshold", "1e-10"},
              // {"--minEigenvalueRatio", "1e-10"},
              {"--output", (output_dir / "spectrum.json").string()},
              {"--precision", std::to_string(precision)},
              {"--verbosity", "debug"},
            };
            runner.create_nested("spectrum")
              .mpi_run({Test_Config::program("spectrum"),
                        default_spectrum_args, args},
                       num_procs);

            // Cannot check block paths if the same spectrum.json
            // is generated several times by different PMP inputs,
            // e.g. pmp.xml and pmp.json.
            bool check_block_paths = pmp_paths.size() == 1;
            diff_spectrum(output_dir / "spectrum.json",
                          data_output_dir / "spectrum.json", precision,
                          diff_precision, check_block_paths);
          }
      }
  }
};
}

namespace
{
Named_Args_Map
build_pmp2sdp_args(const std::string &sdp_format, const bool zip = false)
{
  Named_Args_Map result;
  if(!sdp_format.empty())
    result["--outputFormat"] = sdp_format;
  if(zip)
    result["--zip"] = "";
  return result;
}
}

TEST_CASE("end-to-end_tests")
{
  INFO("End-to-end tests for pmp2sdp + sdpb");
  INFO("On different machines results can vary due to rounding errors, "
       "depending on GMP/MPFR version etc");

  SECTION("sdpa")
  {
    INFO("SDPA examples from sdpa-gmp repository");
    INFO("https://github.com/nakatamaho/sdpa-gmp");

    // Default parameters used in sdpa-gmp, except for the step length
    // reduction, where SDPB has its own default
    const std::string default_sdpb_args
      = "--maxIterations 200 --dualityGapThreshold 1.0e-30 "
        "--initialMatrixScalePrimal 1.0e+4 --initialMatrixScaleDual 1.0e+4 "
        "--maxComplementarity 4.0e+8 "
        "--feasibleCenteringParameter 0.3 "
        "--primalErrorThreshold 1.0e-30 --dualErrorThreshold 1.0e-30 ";
    SECTION("example1")
    {
      End_To_End_Test test("sdpa/example1");
      test.num_procs = 1;
      test.sdpb_out_filenames
        = {"out.txt", "out.json", "x.txt", "Y_matrix_0.txt"};
      test.precision = 200;
      INFO("Optimal objective value: -41.9");
      // NB: we ignore matrix X since it consists of noisy values ~1e-30
      test.default_sdpb_args = boost::program_options::split_unix(
        default_sdpb_args + " --writeSolution x,Y");
      test.run();
    }
    SECTION("example2")
    {
      INFO("Optimal objective value: 3.2062692914757308e+01");
      End_To_End_Test test("sdpa/example2");
      test.num_procs = 1;
      test.sdpb_out_filenames = {"out.txt", "out.json", "x.txt"};
      test.precision = 200;
      // NB: we ignore matrices X and Y since they contain noisy values ~1e-30
      // The old 120K limit no longer forces a split and may exclude thread
      // scratch. The Q_Cholesky test forces ranges across tile boundaries.
      test.default_sdpb_args = boost::program_options::split_unix(
        default_sdpb_args + " --writeSolution x");
      test.check_sdp_normalization = false;
      // run_sdpb_twice = true to test checkpoint loading
      test.run_sdpb_twice = true;
      test.run();
    }
    SECTION("example1-objective-const")
    {
      End_To_End_Test test("sdpa/example1-objective-const");
      test.num_procs = 1;
      test.precision = 200;
      test.sdpb_out_filenames
        = {"out.txt", "out.json", "x.txt", "Y_matrix_0.txt"};
      INFO("Same as example1, but added sdpb.objectiveConst = -0.1 to "
           "objective value.");
      INFO("New objective value: -42");
      INFO("NB: this is an SDPB-only extension of the standard SDPA format!");
      // NB: we ignore matrix X since it consists of noisy values ~1e-30
      test.default_sdpb_args = boost::program_options::split_unix(
        default_sdpb_args + " --writeSolution x,Y");
      test.run();
    }
  }

  SECTION("1d")
  {
    INFO("SDPB test for a simple one-dimensional problem from SDPB Manual:");
    INFO("maximize (-y) s.t. (1 + x^4 + y * (x^4 / 12 + x^2)) >= 0)");

    End_To_End_Test test("1d");
    test.num_procs = 2;
    // Do not check normalization.json because it is absent in pmp-no-optional-fields.json
    test.check_sdp_normalization = false;
    // binary precision 664 is equivalent to decimal precision 200 used in SDPB.m
    // TODO generate input files with precision 768
    test.precision = 664;
    test.run();
  }

  SECTION("1d-old-sampling")
  {
    INFO("SDPB test for a simple one-dimensional problem from SDPB Manual:");
    INFO("maximize (-y) s.t. (1 + x^4 + y * (x^4 / 12 + x^2)) >= 0)");
    INFO("Use old sampling algorithm, sampling data specified explicitly in "
         "XML and JSON");

    End_To_End_Test test("1d-old-sampling");
    test.num_procs = 2;
    // Do not check normalization.json because it is absent for XML
    test.check_sdp_normalization = false;
    test.run();
  }

  SECTION("1d-duplicate-poles")
  {
    INFO("SDPB test for a simple one-dimensional problem from SDPB Manual:");
    INFO("maximize (-y) s.t. (1 + x^4 + y * (x^4 / 12 + x^2)) >= 0)");
    INFO("Here the matrix has a non-trivial prefactor with duplicate poles.");
    INFO("Primal objective, dual objective and the vector y should be similar "
         "to the simple 1d case. The vector x may differ.");
    End_To_End_Test test("1d-duplicate-poles");
    test.num_procs = 2;
    test.run();
  }

  SECTION("1d-constraints")
  {
    INFO("Same as 1d, but with nontrivial semidefiniteness constraints.");
    INFO("See mathematica/Tests.m");
    End_To_End_Test test("1d-constraints");
    test.num_procs = 2;
    test.run();
  }

  SECTION("1d-isolated-zeros")
  {
    INFO("maximize (-y) s.t. (1 + x^4 + y * (x^4 / 12 + x^2)) >= 0) for "
         "x=2/3, x=4/3, and x>=2");
    INFO("SDPB should find primal-dual optimal solution.");
    INFO("Spectrum should find isolated zeros for all blocks corresponding to "
         "x = 4/3.\n"
         "Filenames for such blocks have the form "
         "'constant_x=4%3_dim=$DIM_rank=$RANK.json'.\n"
         "Number of eigenvectors in \"lambda\" is equal to $RANK, "
         "and the length if each vector equals $DIM.");
    End_To_End_Test test("1d-isolated-zeros");
    test.default_sdpb_args = boost::program_options::split_unix(
      "--checkpointInterval 3600 --maxRuntime 1340 "
      "--dualityGapThreshold 1.0e-30 --primalErrorThreshold 1.0e-30 "
      "--dualErrorThreshold 1.0e-30 --initialMatrixScalePrimal 1.0e20 "
      "--initialMatrixScaleDual 1.0e20 --feasibleCenteringParameter 0.1 "
      "--infeasibleCenteringParameter 0.3 --stepLengthReduction 0.7 "
      "--maxComplementarity 1.0e100 --maxIterations 1000 --verbosity 1 "
      "--writeSolution x,y");
    test.num_procs = 1;
    test.check_sdp = false;
    // Write SDP to zip archive  to test that spectrum can read sdp.zip/pmp_info.json
    // (with labels for two of the constraints)
    test.pmp2sdp_args = {{"--zip", ""}};
    test.run();
  }

  SECTION("dfibo-0-0-j=3-c=3.0000-d=3-s=6")
  {
    INFO("pmp2sdp+sdpb test for https://github.com/davidsd/sdpb/issues/124");
    INFO("sdp contains block with empty bilinear_bases_odd, "
         "which caused a bug.");
    INFO("Test data from Harvard cluster, gmp/6.2.1 mpfr/4.2.0");
    End_To_End_Test test("dfibo-0-0-j=3-c=3.0000-d=3-s=6");
    // The solution is whatever feasible point the steps lead to
    test.reduced_diff_precision = End_To_End_Test::step_diff_precision;
    test.default_sdpb_args = boost::program_options::split_unix(
      "--findDualFeasible --findPrimalFeasible "
      "--initialMatrixScalePrimal 1e10 --initialMatrixScaleDual 1e10 "
      "--maxComplementarity 1e30 --dualErrorThreshold 1e-10 "
      "--primalErrorThreshold 1e-153 --maxRuntime 259200 "
      "--checkpointInterval 3600 --maxIterations 1000 "
      "--feasibleCenteringParameter=0.1 --infeasibleCenteringParameter=0.3 "
      "--stepLengthReduction=0.7 "
      "--maxMemory=3.8M"); // forces splitting both P and Q windows
    for(std::string sdp_format : {"", "bin", "json"})
      {
        DYNAMIC_SECTION(
          "format=" << (sdp_format.empty() ? "default(bin)" : sdp_format))
        {
          // write sdp to zip instead of plain directory
          bool zip = true;
          test.pmp2sdp_args = build_pmp2sdp_args(sdp_format, zip);
          test.run();
        }
      }
  }

  SECTION("SingletScalar_cT_test_nmax6")
  {
    INFO("SingletScalar_cT_test_nmax6 from "
         "https://gitlab.com/davidsd/scalars-3d/-/blob/master/src/Projects/"
         "Scalars3d/SingletScalar2020.hs");
    INFO("Test data is generated with SDPB 2.5.1 on Caltech cluster.");
    INFO("SDPB should find primal-dual optimal solution.");
    auto default_sdpb_args = boost::program_options::split_unix(
      "--checkpointInterval 3600 --maxRuntime 1340 "
      "--dualityGapThreshold 1.0e-30 --primalErrorThreshold 1.0e-30 "
      "--dualErrorThreshold 1.0e-30 --initialMatrixScalePrimal 1.0e20 "
      "--initialMatrixScaleDual 1.0e20 --feasibleCenteringParameter 0.1 "
      "--infeasibleCenteringParameter 0.3 --stepLengthReduction 0.7 "
      "--maxComplementarity 1.0e100 --maxIterations 1000 --verbosity 2 "
      "--writeSolution x,y,z");
    SECTION("primal_dual_optimal")
    {
      End_To_End_Test test("SingletScalar_cT_test_nmax6/primal_dual_optimal");
      test.default_sdpb_args = default_sdpb_args;
      // This test is slow, we don't want to run it for both json and binary SDP.
      // json/bin correctness is checked by other tests,
      // so we use only binary SDP here

      test.check_sdp_normalization = true;
      // run_sdpb_twice=true to test checkpoint loading, see https://github.com/davidsd/sdpb/issues/219
      test.run_sdpb_twice = true;
      // In other tests, --threshold and --minEigenvalueRatio are set automatically to sqrt(dualityGap).
      // Here we set them manually to test spectrum argument parsing.
      test.default_spectrum_args = boost::program_options::split_unix(
        "--threshold 1e-10 --minEigenvalueRatio 1e-10");
      test.run();
    }

    SECTION("primal_dual_optimal_reduced")
    {
      INFO("Same as primal_dual_optimal, but with a custom "
           "reducedPrefactor/maxNumPoles for each block.");
      End_To_End_Test test(
        "SingletScalar_cT_test_nmax6/primal_dual_optimal_reduced");
      test.default_sdpb_args = default_sdpb_args;
      test.run();
    }

    SECTION("primal_dual_optimal_reduced_max_num_poles_14")
    {
      INFO("Same as primal_dual_optimal_reduced, but with --maxNumPoles 14.");
      INFO("NB: pmp contains blocks with maxNumPoles from 11 to 17.");
      INFO("The resulting SDP blocks will have numPoles from 11 to 14.");
      End_To_End_Test test("SingletScalar_cT_test_nmax6/"
                           "primal_dual_optimal_reduced_max_num_poles_14");
      test.default_sdpb_args = default_sdpb_args;
      test.pmp2sdp_args = {{"--maxNumPoles", "14"}};
      test.run();
    }
  }

  SECTION("SingletScalarAllowed_test_nmax6")
  {
    INFO("SingletScalarAllowed_test_nmax6 from "
         "https://gitlab.com/davidsd/scalars-3d/-/blob/master/src/Projects/"
         "Scalars3d/SingletScalar2020.hs");
    INFO("Test data is generated with SDPB 2.5.1 on Caltech cluster.");
    std::string name = "SingletScalarAllowed_test_nmax6";
    auto default_sdpb_args = boost::program_options::split_unix(
      "--checkpointInterval 3600 --maxRuntime 1341 "
      "--dualityGapThreshold 1.0e-30 --primalErrorThreshold 1.0e-200 "
      "--dualErrorThreshold 1.0e-200 --initialMatrixScalePrimal 1.0e20 "
      "--initialMatrixScaleDual 1.0e20 --feasibleCenteringParameter 0.1 "
      "--infeasibleCenteringParameter 0.3 --stepLengthReduction 0.7 "
      "--maxComplementarity 1.0e100 --maxIterations 1000 --verbosity 2 "
      "--writeSolution y,z "
      "--detectPrimalFeasibleJump --detectDualFeasibleJump "
      "--maxMemory=100.1K"); // less than one matrix: gives back all unused memory; also test a floating-point value

    SECTION("primal_feasible_jump")
    {
      INFO("SDPB should detect primal feasible jump.");
      name += "/primal_feasible_jump";
      End_To_End_Test test(name);
      // The solution is whatever feasible point the steps lead to
      test.reduced_diff_precision = End_To_End_Test::step_diff_precision;
      test.default_sdpb_args = default_sdpb_args;
      test.sdpb_out_txt_keys = {"terminateReason", "primalObjective",
                                "dualObjective", "dualityGap", "dualError"};
      test.run();
    }
    SECTION("dual_feasible_jump")
    {
      INFO("SDPB should detect dual feasible jump.");
      name += "/dual_feasible_jump";
      End_To_End_Test test(name);
      // The solution is whatever feasible point the steps lead to
      test.reduced_diff_precision = End_To_End_Test::step_diff_precision;
      test.default_sdpb_args = default_sdpb_args;
      test.sdpb_out_txt_keys = {"terminateReason", "primalObjective",
                                "dualObjective", "dualityGap", "primalError"};

      test.run();
    }
  }
}

TEST_CASE("reduced_precision_unreachable_thresholds")
{
  INFO("The error thresholds are below the rounding errors, which count as "
       "zero for a point to be feasible. A solve that computes each direction "
       "with reduced precision must see this as well as one with full "
       "precision: it "
       "ends "
       "at the same optimum, in about as many steps.");
  const int num_procs = 1;
  for(const auto &[name, input] : std::map<std::string, std::string>{
        {"1d", "pmp.json"}, {"1d-isolated-zeros", "pmp.nsv"}})
    DYNAMIC_SECTION(name)
    {
      const Test_Case_Runner runner("reduced_precision_unreachable_thresholds/"
                                    + name);
      const auto pmp = Test_Config::test_data_dir / "end-to-end_tests" / name
                       / "input" / input;
      const std::string sdp = (runner.output_dir / "sdp").string();
      runner.create_nested("pmp2sdp").mpi_run(
        {Test_Config::program("pmp2sdp"),
         Named_Args_Map{{"--input", pmp.string()},
                        {"--output", sdp},
                        {"--precision", "256"}}},
        num_procs);

      const auto count_steps = [&](const std::string &precision) {
        const auto folder = runner.output_dir / precision;
        const Named_Args_Map args{
          {"--sdpDir", sdp},
          {"--searchDirectionPrecision", precision},
          {"--outDir", (folder / "out").string()},
          {"--checkpointDir", (folder / "ck").string()},
          {"--precision", "256"},
          {"--dualityGapThreshold", "1e-20"},
          {"--primalErrorThreshold", "1e-200"},
          {"--dualErrorThreshold", "1e-200"},
          {"--initialMatrixScalePrimal", "1e10"},
          {"--initialMatrixScaleDual", "1e10"},
          {"--stepLengthReduction", "0.5"}};
        runner.create_nested("sdpb-" + precision)
          .mpi_run({Test_Config::program("sdpb"), args}, num_procs);
        REQUIRE(Parse_Sdpb_Out_Txt(folder / "out" / "out.txt").terminate_reason
                == "found primal-dual optimal solution");
        std::ifstream file(folder / "out" / "iterations.json");
        rapidjson::IStreamWrapper stream(file);
        rapidjson::Document iterations;
        iterations.ParseStream(stream);
        REQUIRE(iterations.IsArray());
        return int(iterations.Size());
      };
      const int full = count_steps("full");
      const int reduced = count_steps("reduced");
      CAPTURE(full, reduced);
      REQUIRE(std::abs(reduced - full) <= 5);
    }
}

// Maximize y such that 1e-20 (1 - y + x + x^2) >= 0 for x >= 0, and the constant
// 3 - y >= 0. The optimum is y = 1.
struct Small_Problem
{
  const Test_Case_Runner runner;
  const std::string precision = "512";

  explicit Small_Problem(const std::string &name) : runner(name)
  {
    fs::create_directories(runner.output_dir);
    std::ofstream(path("pmp.json")) << R"({"objective": ["0", "1"],
 "normalization": ["1", "0"],
 "PositiveMatrixWithPrefactorArray": [
  {"DampedRational": {"base": "0.36787944117144232159552377016146",
    "constant": "1", "poles": ["-1", "-2"]},
   "polynomials": [[[["1e-20", "1e-20", "1e-20"], ["-1e-20"]]]]},
  {"DampedRational": {"base": "1", "constant": "1", "poles": []},
   "polynomials": [[[["3"], ["-1"]]]]}]})";
  }
  std::string path(const std::string &file) const
  {
    return (runner.output_dir / file).string();
  }
  void run(const std::string &program, const std::string &run_name,
           Named_Args_Map args, const int num_procs) const
  {
    args["--precision"] = precision;
    runner.create_nested(run_name).mpi_run(
      {Test_Config::program(program), args}, num_procs);
  }
  void convert(const std::string &sdp, Named_Args_Map args) const
  {
    args["--input"] = path("pmp.json");
    args["--output"] = path(sdp);
    run("pmp2sdp", sdp + "_run", args, 2);
  }
  void solve(const std::string &sdp, const std::string &out,
             Named_Args_Map args) const
  {
    args["--sdpDir"] = path(sdp);
    args["--outDir"] = path(out);
    args["--checkpointDir"] = path(out + ".ck");
    args["--noFinalCheckpoint"] = "";
    args["--writeSolution"] = "x,y,z,X,Y";
    run("sdpb", out + "_run", args,
        std::min(2, Test_Config::max_sdpb_processes));
  }
};

TEST_CASE("spectrum_constant_constraint")
{
  INFO("The constant constraint is far from active: spectrum finds no zero of "
       "it, at whatever points and in whatever basis the SDP is written.");
  const auto [name, pmp2sdp_args]
    = GENERATE(table<std::string, Named_Args_Map>(
      {{"samplePoints", {}},
       {"poleQuadrature", {{"--encodingPoints", "poleQuadrature"}}},
       {"working_basis",
        {{"--encodingPoints", "poleQuadrature"},
         {"--workingBasisPrecision", "200"}}}}));
  CAPTURE(name);
  const Small_Problem problem("spectrum_constant_constraint/" + name);
  problem.convert("sdp", pmp2sdp_args);
  problem.solve("sdp", "out", {});
  problem.run("spectrum", "spectrum",
              {{"--pmpInfo", problem.path("sdp/pmp_info.json")},
               {"--solution", problem.path("out")},
               {"--output", problem.path("spectrum.json")}},
              2);

  std::ifstream is(problem.path("spectrum.json"));
  rapidjson::IStreamWrapper wrapper(is);
  rapidjson::Document document;
  document.ParseStream(wrapper);
  REQUIRE(!document.HasParseError());
  REQUIRE(document.Size() == 2);
  REQUIRE(document[0]["zeros"].Size() == 1);
  REQUIRE(document[1]["zeros"].Size() == 0);
}

TEST_CASE("iterate_of_another_sdp")
{
  INFO("The recipe in Usage.md: write an SDP in the working basis of another "
       "one, and start from an iterate of that one");
  const Small_Problem problem("iterate_of_another_sdp");
  problem.convert("old_sdp", {{"--encodingPoints", "poleQuadrature"},
                              {"--workingBasisPrecision", "200"}});
  problem.convert("sdp", {{"--encodingPoints", "poleQuadrature"},
                          {"--workingBasisFrom", problem.path("old_sdp")}});
  problem.solve("old_sdp", "old_out", {});
  problem.solve("sdp", "out",
                {{"--initialCheckpointDir", problem.path("old_out")}});
  const Parse_Sdpb_Out_Txt out(problem.path("out/out.txt"));
  REQUIRE(out.terminate_reason == "found primal-dual optimal solution");
}

TEST_CASE("spectrum_dualityGap")
{
  INFO("spectrum reads dualityGap from out.json, or from out.txt if the "
       "solution has no out.json (written by SDPB before out.json) or "
       "out.txt is newer (rewritten by such an SDPB). "
       "The file that should not be read is empty, so reading it fails.");
  const auto data_dir
    = Test_Config::test_data_dir / "end-to-end_tests" / "1d" / "output";
  // Precision of the 1d test above
  const int precision = 664;
  const int diff_precision = 99;

  // Copy the 1d solution, which has out.txt and no out.json
  const auto copy_solution = [&](const Test_Case_Runner &runner) {
    const auto solution_dir = runner.output_dir / "out";
    fs::create_directories(runner.output_dir);
    fs::copy(data_dir / "out", solution_dir, fs::copy_options::recursive);
    REQUIRE(!exists(solution_dir / "out.json"));
    return solution_dir;
  };
  const auto make_empty
    = [](const fs::path &path) { std::ofstream os(path, std::ios::trunc); };
  const auto run_spectrum
    = [&](const Test_Case_Runner &runner, const fs::path &solution_dir) {
        const auto output = runner.output_dir / "spectrum.json";
        const Named_Args_Map args{
          {"--pmpInfo", (data_dir / "sdp" / "pmp_info.json").string()},
          {"--solution", solution_dir.string()},
          {"--output", output.string()},
          {"--precision", std::to_string(precision)},
        };
        runner.mpi_run({Test_Config::program("spectrum"), args}, 2);
        diff_spectrum(output, data_dir / "spectrum.json", precision,
                      diff_precision, false);
      };
  const auto hour = std::chrono::hours(1);

  SECTION("out.txt")
  {
    INFO("No out.json: out.txt is read");
    const Test_Case_Runner runner("spectrum_dualityGap/out.txt");
    run_spectrum(runner, copy_solution(runner));
  }
  SECTION("out.json")
  {
    INFO("out.json is newer than out.txt: out.json is read");
    const Test_Case_Runner runner("spectrum_dualityGap/out.json");
    const auto solution_dir = copy_solution(runner);
    const auto out_txt = solution_dir / "out.txt";
    const auto out_json = solution_dir / "out.json";
    {
      const Float_Binary_Precision prec(precision, diff_precision);
      std::ofstream(out_json)
        << R"({"dualityGap": ")"
        << Parse_Sdpb_Out_Txt(out_txt).float_map.at("dualityGap") << "\"}";
    }
    make_empty(out_txt);
    fs::last_write_time(out_txt, fs::last_write_time(out_json) - hour);
    run_spectrum(runner, solution_dir);
  }
  SECTION("stale_out.json")
  {
    INFO("out.txt is newer than out.json: out.txt is read, with a warning "
         "that names out.json");
    const Test_Case_Runner runner("spectrum_dualityGap/stale_out.json");
    const auto solution_dir = copy_solution(runner);
    const auto out_txt = solution_dir / "out.txt";
    const auto out_json = solution_dir / "out.json";
    make_empty(out_json);
    fs::last_write_time(out_json, fs::last_write_time(out_txt) - hour);
    run_spectrum(runner, solution_dir);

    std::ifstream is(runner.stderr_path);
    const std::string err(std::istreambuf_iterator<char>(is), {});
    CAPTURE(err);
    REQUIRE(err.find(out_json.string()) != std::string::npos);
  }
}
}
