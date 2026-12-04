#include "integration_tests/common.hxx"

#include <cstdlib>

#include <boost/program_options/parsers.hpp>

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

  struct End_To_End_Test
  {
    std::string name;
    int num_procs = 6;
    int precision = 768;
    // Compare up to dualityGapThreshold = 1e-30 ~ 2^{-99.7}
    int diff_precision = 99;
    Named_Args_Map pmp2sdp_args;
    std::vector<std::string> default_sdpb_args;
    std::vector<std::string> sdpb_out_filenames;
    std::vector<std::string> sdpb_out_txt_keys;
    bool check_sdp = true;
    bool check_sdp_normalization = true;
    bool run_sdpb_twice = false;
    // Appended to the output directory name, to run the same test data
    // with different sdpb options
    std::string runner_name_suffix;
    std::vector<std::string> default_spectrum_args;
    // Appended to the output directory name, for tests that run the same
    // input with other pmp2sdp arguments
    std::string runner_suffix;
    // Binary precision of the spectrum comparison (0: diff_precision)
    int spectrum_diff_precision = 0;
    // Compare the spectrum's per-block error estimates
    bool check_spectrum_error = true;
    // The reference outputs are compared iteration by iteration up to
    // diff_precision. sdpb computes the step length in double,
    // which moves every row's P-step and D-step, and so every iterate, at
    // ~1e-16. So the comparison with the references runs sdpb with the step
    // length the references used (SDPB_TEST_HOOKS=hermitian_eig_step_length,
    // added to the section's hooks); every other method is sdpb's
    // behaviour. With false, sdpb runs as a user runs it: such a section
    // compares the final answer only (sdpb_out_filenames, sdpb_out_txt_keys).
    bool reference_step_length = true;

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
      auto format_description
        = sdp_format.empty() ? "default(bin)" : sdp_format;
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
          runner_name += runner_name_suffix;
          if(!runner_suffix.empty())
            runner_name += "/" + runner_suffix;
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

          // sdpb
          {
            std::string hooks;
            if(const char *h = std::getenv("SDPB_TEST_HOOKS"))
              hooks = h;
            if(reference_step_length)
              hooks += (hooks.empty() ? "" : ",")
                       + std::string("hermitian_eig_step_length");
            CAPTURE(hooks);
            Env_Guard hooks_guard({{"SDPB_TEST_HOOKS", hooks}});
            Named_Args_Map args{
              {"--precision", std::to_string(precision)},
              {"--sdpDir", sdp_path},
              {"--outDir", (output_dir / "out").string()},
              {"--checkpointDir", (output_dir / "ck").string()}};
            runner.create_nested("sdpb").mpi_run(
              {Test_Config::program("sdpb"), default_sdpb_args, args},
              num_procs);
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
                            spectrum_diff_precision != 0
                              ? spectrum_diff_precision
                              : diff_precision,
                            check_block_paths, check_spectrum_error);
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

    // Default parameters used in sdpa-gmp
    const std::string default_sdpb_args
      = "--maxIterations 200 --dualityGapThreshold 1.0e-30 "
        "--initialMatrixScalePrimal 1.0e+4 --initialMatrixScaleDual 1.0e+4 "
        "--maxComplementarity 4.0e+8 "
        "--feasibleCenteringParameter 0.3 stepLengthReduction 0.9 "
        "--primalErrorThreshold 1.0e-30 --dualErrorThreshold 1.0e-30 ";
    SECTION("example1")
    {
      End_To_End_Test test("sdpa/example1");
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
      test.precision = 200;
      // NB: we ignore matrices X and Y since they contain noisy values ~1e-30
      // This problem requires 100-130KB,
      // so 120K is forcing SDPB to split memory windows.
      test.default_sdpb_args = boost::program_options::split_unix(
        default_sdpb_args + " --writeSolution x --maxMemory 120K");
      test.check_sdp_normalization = false;
      // run_sdpb_twice = true to test checkpoint loading
      test.run_sdpb_twice = true;
      test.run();
    }
    SECTION("example1-objective-const")
    {
      End_To_End_Test test("sdpa/example1-objective-const");
      test.precision = 200;
      test.sdpb_out_filenames = {"out.txt", "x.txt"};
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

  SECTION("1d, El's kernels")
  {
    INFO("Same as 1d, with the reference paths that the multimodular "
         "kernels replaced (SDPB_TEST_HOOKS=el_trsm,el_cholesky_Q,dense_B; "
         "before, the default).");
    End_To_End_Test test("1d");
    test.num_procs = 2;
    test.check_sdp_normalization = false;
    test.precision = 664;
    test.runner_name_suffix = "/elKernels";
    Env_Guard env_guard({{"SDPB_TEST_HOOKS", "el_trsm,el_cholesky_Q,dense_B"}});
    test.run();
  }

  SECTION("1d, sdpb's step length")
  {
    INFO("Same as 1d, with sdpb exactly as a user runs it: the step length "
         "in double. Every iterate then differs from the "
         "reference's at ~1e-16, so only the final answer is compared, up to "
         "diff_precision (the duality gap threshold, 1e-30): "
         "terminateReason, the objectives and y.");
    End_To_End_Test test("1d");
    test.num_procs = 2;
    test.check_sdp_normalization = false;
    test.precision = 664;
    test.runner_name_suffix = "/stepLengthDouble";
    test.reference_step_length = false;
    test.sdpb_out_filenames = {"out.txt", "y.txt"};
    // spectrum's "error" is a residual of the final iterate (~1e-26 here),
    // which moves with the iterate's last digits
    test.check_spectrum_error = false;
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
      "--procGranularity 1 --writeSolution x,y");
    test.num_procs = 1;
    test.check_sdp = false;
    // Write SDP to zip archive  to test that spectrum can read sdp.zip/pmp_info.json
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
    test.default_sdpb_args = boost::program_options::split_unix(
      "--findDualFeasible --findPrimalFeasible "
      "--initialMatrixScalePrimal 1e10 --initialMatrixScaleDual 1e10 "
      "--maxComplementarity 1e30 --dualErrorThreshold 1e-10 "
      "--primalErrorThreshold 1e-153 --maxRuntime 259200 "
      "--checkpointInterval 3600 --maxIterations 1000 "
      "--feasibleCenteringParameter=0.1 --infeasibleCenteringParameter=0.3 "
      "--stepLengthReduction=0.7 "
      // forces splitting both P and Q windows. With the multimodular
      // kernels (the behaviour) this SDP needs at least 11.8 MB at 6 ranks
      // and 768 bits; at 12M the output window splits by 2 and the input
      // window by 41 (at 12.5M the output window no longer splits). Was 3.8M
      // on El's kernels.
      "--maxMemory=12M");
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
    SECTION("two_set_encoding")
    {
      INFO("The same problem with --encodingPoints functionalMatched: its "
           "48 degree-0 blocks keep the default encoding, the others are "
           "re-encoded; SDPB must reach the same verdict.");
      test.pmp2sdp_args = {{"--encodingPoints", "functionalMatched"}};
      test.runner_suffix = "two_set_encoding";
      test.check_sdp = false;
      test.sdpb_out_filenames = {"out.txt"};
      test.sdpb_out_txt_keys = {"terminateReason"};
      test.run();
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
      "--procGranularity 1 --writeSolution x,y,z");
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

    SECTION("primal_dual_optimal, El's kernels")
    {
      INFO("Same as primal_dual_optimal, with the reference paths that the "
           "CPU methods replaced: El::Cholesky and El::Trsm for the Schur "
           "complement blocks and Q, dense B, the Q solves on all ranks, Q's "
           "residues by FLINT, Q's syrk dense, the step length by "
           "El::HermitianEig (before, the default).");
      End_To_End_Test test("SingletScalar_cT_test_nmax6/primal_dual_optimal");
      test.default_sdpb_args = default_sdpb_args;
      test.runner_name_suffix = "/elKernels";
      Env_Guard env_guard(
        {{"SDPB_TEST_HOOKS", "el_trsm,el_cholesky_Q,dense_B,q_solve_ranks=0,"
                             "q_node_paths_off,q_residues_reference,"
                             "dense_syrk,hermitian_eig_step_length"}});
      // as primal_dual_optimal: also checks restarting from the checkpoint
      test.run_sdpb_twice = true;
      test.run();
    }

    SECTION("primal_dual_optimal, multimodular small base")
    {
      INFO("Same as primal_dual_optimal (the multimodular kernels), with the "
           "multimodular base size lowered (SDPB_MULTIMODULAR_BASE_SIZE=4, "
           "and SDPB_MULTIMODULAR_DISTRIBUTED_MIN=8), so that the Schur "
           "complement blocks (24 to 31 rows here) go through the "
           "multimodular GEMM, Trsm and CRT instead of the BigFloat base "
           "case. Here every block is on a one-rank group, so the "
           "distributed Cholesky does not run (the unit test "
           "Multimodular_Block_Factor covers it).");
      End_To_End_Test test("SingletScalar_cT_test_nmax6/primal_dual_optimal");
      test.default_sdpb_args = default_sdpb_args;
      test.runner_name_suffix = "/multimodularTrsmSmallBase";
      // the reference outputs come from two runs (a restart from the
      // checkpoint), so this one also restarts through the kernels
      test.run_sdpb_twice = true;
      // Restores the environment even if the test fails
      struct Env_Guard
      {
        Env_Guard()
        {
          setenv("SDPB_MULTIMODULAR_BASE_SIZE", "4", 1);
          setenv("SDPB_MULTIMODULAR_DISTRIBUTED_MIN", "8", 1);
        }
        ~Env_Guard()
        {
          unsetenv("SDPB_MULTIMODULAR_BASE_SIZE");
          unsetenv("SDPB_MULTIMODULAR_DISTRIBUTED_MIN");
        }
      } env_guard;
      test.run();
    }

    SECTION("primal_dual_optimal, Q's Cholesky in panels of 8")
    {
      INFO("Same as primal_dual_optimal, with the Cholesky of Q by "
           "multimodular BLAS in panels of 8 columns on the 6 ranks' grid "
           "(equal at working precision).");
      End_To_End_Test test("SingletScalar_cT_test_nmax6/primal_dual_optimal");
      test.default_sdpb_args = default_sdpb_args;
      test.runner_name_suffix = "/multimodularCholeskyQ";
      // (was --multimodularCholeskyQ 8)
      Env_Guard env_guard({{"SDPB_TEST_HOOKS", "q_cholesky_panel=8"}});
      // the reference outputs come from two runs (a restart)
      test.run_sdpb_twice = true;
      test.run();
    }

    SECTION("primal_dual_optimal, Q solves on 2 ranks")
    {
      INFO("Same as primal_dual_optimal, with the Q solves on a sub-grid of "
           "2 of the 6 ranks and the solve cache (equal at working "
           "precision).");
      End_To_End_Test test("SingletScalar_cT_test_nmax6/primal_dual_optimal");
      test.default_sdpb_args = default_sdpb_args;
      test.runner_name_suffix = "/qSolveRanks";
      // (was --qSolveRanks 2 --qSolveCache)
      Env_Guard env_guard({{"SDPB_TEST_HOOKS", "q_solve_ranks=2"}});
      // the reference outputs come from two runs (a restart)
      test.run_sdpb_twice = true;
      test.run();
    }

    SECTION("primal_dual_optimal, node options on two fake nodes")
    {
      INFO("Same as primal_dual_optimal, with the multimodular Cholesky of Q "
           "in panels of 8 (Q is 20 x 20: three panels, two trailing "
           "updates), its node options and the solve cache, the 6 ranks "
           "split into two nodes by SDPB_FAKE_NODES=2. The multimodular base "
           "size is 4 (SDPB_MULTIMODULAR_BASE_SIZE), so that the diagonal "
           "blocks' node factorization runs the multimodular kernels.");
      End_To_End_Test test("SingletScalar_cT_test_nmax6/primal_dual_optimal");
      test.default_sdpb_args = default_sdpb_args;
      test.runner_name_suffix = "/nodeOptions";
      // the reference outputs come from two runs (a restart)
      test.run_sdpb_twice = true;
      // Restores the environment even if the test fails
      struct Env_Guard
      {
        Env_Guard()
        {
          setenv("SDPB_FAKE_NODES", "2", 1);
          setenv("SDPB_MULTIMODULAR_BASE_SIZE", "4", 1);
          // (was --multimodularCholeskyQ 8)
          setenv("SDPB_TEST_HOOKS", "q_cholesky_panel=8", 1);
        }
        ~Env_Guard()
        {
          unsetenv("SDPB_FAKE_NODES");
          unsetenv("SDPB_MULTIMODULAR_BASE_SIZE");
          unsetenv("SDPB_TEST_HOOKS");
        }
      } env_guard;
      test.run();
    }

    SECTION("primal_dual_optimal, sdpb's step length")
    {
      INFO("Same as primal_dual_optimal, with sdpb exactly as a user runs "
           "it: the step length in double. Every iterate "
           "then differs from the reference's at ~1e-16, so only the final "
           "answer is compared, up to diff_precision (the duality gap "
           "threshold, 1e-30): terminateReason, the objectives, y and z, "
           "and the spectrum.");
      End_To_End_Test test("SingletScalar_cT_test_nmax6/primal_dual_optimal");
      test.default_sdpb_args = default_sdpb_args;
      test.runner_name_suffix = "/stepLengthDouble";
      test.reference_step_length = false;
      test.sdpb_out_filenames = {"out.txt", "y.txt", "z.txt"};
      // spectrum's "error" is a residual of the final iterate (~1e-26 here),
      // which moves with the iterate's last digits
      test.check_spectrum_error = false;
      // and its zeros move with them too (by ~1e-28 relative here): compared
      // to 64 bits
      test.spectrum_diff_precision = 64;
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

    SECTION("primal_dual_optimal_reduced_max_num_poles_14_two_set_encoding")
    {
      INFO("Same as primal_dual_optimal_reduced_max_num_poles_14, with "
           "--encodingPoints functionalMatched (two-set encoding).");
      INFO("The SDP is written at other points, but the polynomial program "
           "is the same, so the optimum, y and the spectrum must be the "
           "default's, up to the accuracy to which SDPB determines them on "
           "another central path. The default encoding itself, started at "
           "initialMatrixScale 1e21 instead of 1e20, moves y by 2e-23 and "
           "the spectrum's OPE coefficients by 5e-15 (relative); the two-set "
           "encoding moves them by 6e-23 and 2e-14. So y and the objectives "
           "are compared to 64 bits (5e-20), the spectrum to 40 (1e-12).");
      End_To_End_Test test("SingletScalar_cT_test_nmax6/"
                           "primal_dual_optimal_reduced_max_num_poles_14");
      test.default_sdpb_args = default_sdpb_args;
      test.pmp2sdp_args = {{"--maxNumPoles", "14"},
                           {"--encodingPoints", "functionalMatched"}};
      test.runner_suffix = "two_set_encoding";
      test.check_sdp = false;
      test.diff_precision = 64;
      test.spectrum_diff_precision = 40;
      // spectrum's "error" is a residual of the encoded SDP (1e-28 to 1e-33
      // a block in the default encoding, down to 1e-51 in the two-set one)
      test.check_spectrum_error = false;
      test.sdpb_out_filenames = {"out.txt", "y.txt"};
      test.sdpb_out_txt_keys
        = {"terminateReason", "primalObjective", "dualObjective"};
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
      "--procGranularity 1 --writeSolution y,z "
      "--detectPrimalFeasibleJump --detectDualFeasibleJump "
      "--maxSharedMemory=100.1K"); // forces split_factor=3 for Q window; also test floating-point --maxSharedMemory value

    SECTION("primal_feasible_jump")
    {
      INFO("SDPB should detect primal feasible jump.");
      name += "/primal_feasible_jump";
      End_To_End_Test test(name);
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
      test.default_sdpb_args = default_sdpb_args;
      test.sdpb_out_txt_keys = {"terminateReason", "primalObjective",
                                "dualObjective", "dualityGap", "primalError"};

      test.run();
    }
    for(const std::string jump : {"primal_feasible_jump", "dual_feasible_jump"})
      DYNAMIC_SECTION(jump << ", sdpb's step length")
      {
        INFO("Same as " << jump << ", with sdpb exactly as a user runs it: "
             "the step length in double. The call stops "
             "at a jump, before convergence, so its iterate differs from the "
             "reference's at ~1e-16 and only the verdict is compared.");
        End_To_End_Test test(name + "/" + jump);
        test.default_sdpb_args = default_sdpb_args;
        test.runner_name_suffix = "/stepLengthDouble";
        test.reference_step_length = false;
        test.sdpb_out_filenames = {"out.txt"};
        test.sdpb_out_txt_keys = {"terminateReason"};
        test.run();
      }
  }
}
