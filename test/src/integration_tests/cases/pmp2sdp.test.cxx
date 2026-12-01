#include "integration_tests/common.hxx"
#include "integration_tests/util/Parse_SDP.hxx"
#include "sdpb_util/Boost_Float.hxx"

#include <rapidjson/document.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>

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

  SECTION("streamed polynomial segments")
  {
    // At x = 0 and 1 with unit scaling, B contains minus the values of
    // the two variable polynomials for each upper-triangular matrix entry.
    // The off-diagonal polynomial 7x has a zero sample and a nonzero one.
    Test_Util::Test_Case_Runner runner("pmp2sdp/streamed_segments");
    auto args = default_args;
    args["--input"] = (Test_Config::test_data_dir / "pmp2sdp" / "streamed"
                       / "pmp.json").string();
    const auto output = runner.output_dir / "sdp";
    args["--output"] = output.string();
    args["--outputFormat"] = "json";
    runner.mpi_run({Test_Config::program("pmp2sdp"), args}, 1);

    std::ifstream file(output / "block_data_0.json");
    REQUIRE(file.good());
    const std::string text{std::istreambuf_iterator<char>(file), {}};
    rapidjson::Document doc;
    doc.Parse(text.c_str());
    REQUIRE(doc.IsObject());
    REQUIRE(doc.HasMember("B"));
    const auto &matrix = doc["B"];
    REQUIRE(matrix.IsArray());
    const int expected[][2] = {{0, -2}, {0, -5}, {0, 0},
                               {-7, 0}, {2, 0}, {2, 0}};
    REQUIRE(matrix.Size() == 6);
    for(unsigned row = 0; row < matrix.Size(); ++row)
      {
        REQUIRE(matrix[row].IsArray());
        REQUIRE(matrix[row].Size() == 2);
        for(unsigned col = 0; col < 2; ++col)
          {
            CAPTURE(row, col);
            REQUIRE(matrix[row][col].IsString());
            REQUIRE(El::BigFloat(matrix[row][col].GetString())
                    == El::BigFloat(expected[row][col]));
          }
      }
  }

  SECTION("number of ranks")
  {
    INFO("pmp2sdp on 1 and 3 ranks writes the same SDP, byte for byte "
         "(except control.json, which records the command). pmp_info.json "
         "used to depend on which rank owned each block: its prefactors "
         "were sent through El::BigFloat, which rounds Boost_Float values "
         "at 768 bits.");
    const auto input = Test_Config::test_data_dir / "end-to-end_tests"
                       / "SingletScalar_cT_test_nmax6"
                       / "primal_dual_optimal" / "input" / "pmp.nsv";
    Test_Util::Test_Case_Runner runner("pmp2sdp/number_of_ranks");
    Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
    args["--input"] = input.string();
    args["--precision"] = "768";
    std::map<int, fs::path> sdp;
    for(const int num_procs : {1, 3})
      {
        sdp[num_procs] = runner.output_dir / ("sdp_np" + std::to_string(num_procs));
        args["--output"] = sdp[num_procs].string();
        runner.create_nested("np" + std::to_string(num_procs))
          .mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs);
      }
    auto read = [](const fs::path &path) {
      std::ifstream is(path, std::ios::binary);
      REQUIRE(is.good());
      return std::string(std::istreambuf_iterator<char>(is), {});
    };
    size_t num_files = 0;
    for(const auto &entry : fs::directory_iterator(sdp[1]))
      {
        const auto name = entry.path().filename();
        if(name == "control.json")
          continue;
        CAPTURE(name);
        REQUIRE(fs::exists(sdp[3] / name));
        REQUIRE(read(entry.path()) == read(sdp[3] / name));
        ++num_files;
      }
    REQUIRE(num_files > 2);
  }

  SECTION("reuseSdp")
  {
    INFO("pmp2sdp --reuseSdp: in a list of input files where some have new "
         "paths (as in a scan, where only some files change), the blocks of "
         "the others are linked from the previous SDP. The result must be "
         "byte-identical to a full build of the same list, except "
         "control.json, which records the command.");
    const auto orig_input
      = Test_Config::test_data_dir / "end-to-end_tests"
        / "SingletScalar_cT_test_nmax6" / "primal_dual_optimal" / "input";
    Test_Util::Test_Case_Runner runner("pmp2sdp/reuseSdp");
    const auto input = runner.output_dir / "input";
    fs::create_directories(runner.output_dir);
    fs::copy(orig_input, input, fs::copy_options::recursive);

    // the list of input files (NUL-separated, relative to the list)
    std::vector<std::string> files;
    {
      std::ifstream is(input / "pmp.nsv", std::ios::binary);
      std::string entry;
      while(std::getline(is, entry, '\0'))
        if(!entry.empty())
          files.push_back(entry);
    }
    REQUIRE(files.size() > 3);
    // the objective, the normalization and one more matrix get new paths
    // (same contents), as a changed file would in a scan; the list is also
    // reversed, so that the reused blocks get new block indices
    std::vector<std::string> new_files(files);
    for(size_t i = 0; i < 3; ++i)
      {
        new_files[i] = "json/new_" + std::to_string(i) + ".json";
        fs::copy_file(input / files[i], input / new_files[i]);
      }
    std::reverse(new_files.begin(), new_files.end());
    {
      std::ofstream os(input / "pmp_new.nsv", std::ios::binary);
      for(const auto &f : new_files)
        os << f << '\0';
    }

    Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
    args["--precision"] = "768";
    args["--input"] = (input / "pmp.nsv").string();
    const auto sdp_old = runner.output_dir / "sdp_old";
    args["--output"] = sdp_old.string();
    runner.create_nested("old").mpi_run({Test_Config::program("pmp2sdp"), args});

    args["--input"] = (input / "pmp_new.nsv").string();
    const auto sdp_full = runner.output_dir / "sdp_full";
    args["--output"] = sdp_full.string();
    runner.create_nested("full").mpi_run({Test_Config::program("pmp2sdp"), args});

    Test_Util::Test_Case_Runner::Named_Args_Map reuse_args(args);
    reuse_args["--reuseSdp"] = sdp_old.string();
    const auto sdp_reuse = runner.output_dir / "sdp_reuse";
    reuse_args["--output"] = sdp_reuse.string();
    runner.create_nested("reuse").mpi_run({Test_Config::program("pmp2sdp"), reuse_args});

    auto read = [](const fs::path &path) {
      std::ifstream is(path, std::ios::binary);
      return std::string(std::istreambuf_iterator<char>(is), {});
    };
    size_t num_files = 0, num_linked = 0;
    for(const auto &entry : fs::directory_iterator(sdp_full))
      {
        const auto name = entry.path().filename();
        if(name == "control.json")
          continue;
        CAPTURE(name);
        REQUIRE(fs::exists(sdp_reuse / name));
        REQUIRE(read(sdp_reuse / name) == read(entry.path()));
        ++num_files;
        if(fs::hard_link_count(sdp_reuse / name) > 1)
          ++num_linked;
      }
    for(const auto &entry : fs::directory_iterator(sdp_reuse))
      REQUIRE(fs::exists(sdp_full / entry.path().filename()));
    REQUIRE(num_files > 0);
    // the unchanged files' blocks are linked, not rebuilt
    REQUIRE(num_linked > 0);

    // The same under a two-set encoding with a points file
    // (--encodingPoints file), which converts at a working precision above
    // --precision: normalization.json holds the normalization truncated to
    // --precision, and the reuse check must compare it with the same. The
    // points file is indexed by block, so the list keeps its order here and
    // only the paths change. The SDPs are written on 4 ranks and the reuse
    // runs on one.
    {
      std::vector<std::string> same_order(files);
      for(size_t i = 0; i < 3; ++i)
        same_order[i] = new_files[new_files.size() - 1 - i];
      {
        std::ofstream os(input / "pmp_same_order.nsv", std::ios::binary);
        for(const auto &f : same_order)
          os << f << '\0';
      }
      Test_Util::Test_Case_Runner::Named_Args_Map file_args(default_args);
      // 512 bits: the input's normalization has 233-digit decimals, more than
      // --precision prints (156), so truncating it changes its text, as at
      // the walk's 512 bits (e.g. "-942079.999...9" -> "-942080")
      file_args["--precision"] = "512";
      // Using the default points here gives zero start exponents, including
      // for skipped blocks. Generate a points file with a nontrivial scale.
      file_args["--input"] = (input / "pmp.nsv").string();
      const auto matched = runner.output_dir / "sdp_matched";
      file_args["--encodingPoints"] = "functionalMatched";
      file_args["--output"] = matched.string();
      runner.create_nested("matched").mpi_run(
        {Test_Config::program("pmp2sdp"), file_args});

      file_args["--encodingPoints"] = "file";
      file_args["--encodingPointsFile"] = (matched / "pmp_info.json").string();
      const auto file_old = runner.output_dir / "sdp_file_old";
      file_args["--output"] = file_old.string();
      runner.create_nested("file_old").mpi_run(
        {Test_Config::program("pmp2sdp"), file_args}, 4);

      file_args["--input"] = (input / "pmp_same_order.nsv").string();
      const auto file_full = runner.output_dir / "sdp_file_full";
      file_args["--output"] = file_full.string();
      runner.create_nested("file_full").mpi_run(
        {Test_Config::program("pmp2sdp"), file_args}, 4);

      auto file_reuse_args = file_args;
      file_reuse_args["--reuseSdp"] = file_old.string();
      const auto file_reuse = runner.output_dir / "sdp_file_reuse";
      file_reuse_args["--output"] = file_reuse.string();
      runner.create_nested("file_reuse").mpi_run(
        {Test_Config::program("pmp2sdp"), file_reuse_args}, 1);

      size_t file_files = 0, file_linked = 0;
      for(const auto &entry : fs::directory_iterator(file_full))
        {
          const auto name = entry.path().filename();
          if(name == "control.json")
            continue;
          CAPTURE(name);
          REQUIRE(fs::exists(file_reuse / name));
          REQUIRE(read(file_reuse / name) == read(entry.path()));
          ++file_files;
          if(fs::hard_link_count(file_reuse / name) > 1)
            ++file_linked;
        }
      REQUIRE(file_files > 0);
      REQUIRE(file_linked > 0);
      // control.json: a reused block keeps the start scale the old SDP
      // wrote for it, which is the full write's
      auto start_scale = [&](const fs::path &sdp) {
        rapidjson::Document doc;
        doc.Parse(read(sdp / "control.json").c_str());
        REQUIRE(doc.IsObject());
        REQUIRE(doc.HasMember("initial_scale_log2"));
        std::vector<int64_t> e;
        for(const auto &v : doc["initial_scale_log2"].GetArray())
          e.push_back(v.GetInt64());
        return e;
      };
      const auto e_full = start_scale(file_full);
      const auto e_reuse = start_scale(file_reuse);
      CAPTURE(e_full, e_reuse);
      bool linked_nonzero_scale = false;
      for(size_t b = 0; b < e_full.size(); ++b)
        {
          const auto name = "block_data_" + std::to_string(b) + ".bin";
          if(e_full[b] != 0 && fs::equivalent(file_old / name, file_reuse / name))
            linked_nonzero_scale = true;
        }
      REQUIRE(linked_nonzero_scale);
      REQUIRE(e_reuse == e_full);
    }

    // a previous SDP at another precision must be refused
    {
      auto refused_args = reuse_args;
      refused_args["--precision"] = "640";
      refused_args["--output"] = (runner.output_dir / "sdp_refused").string();
      runner.create_nested("refused").mpi_run(
        {Test_Config::program("pmp2sdp"), refused_args}, 2, 1,
        "requires the old SDP to have the same precision");
    }
    // ... and so must a changed normalization (read from a new file)
    {
      const auto normalization_file = std::find_if(
        new_files.begin(), new_files.end(), [&](const std::string &f) {
          return f.find("new_") != std::string::npos
                 && read(input / f).find("normalization")
                      != std::string::npos;
        });
      REQUIRE(normalization_file != new_files.end());
      std::string text = read(input / *normalization_file);
      // change the first digit after the first '"' of a number
      const auto pos = text.find_first_of("123456789",
                                          text.find("normalization"));
      REQUIRE(pos != std::string::npos);
      text[pos] = text[pos] == '9' ? '8' : char(text[pos] + 1);
      {
        std::ofstream os(input / *normalization_file, std::ios::binary);
        os << text;
      }
      auto refused_args = reuse_args;
      refused_args["--output"]
        = (runner.output_dir / "sdp_refused_normalization").string();
      runner.create_nested("refused_normalization")
        .mpi_run({Test_Config::program("pmp2sdp"), refused_args}, 2, 1,
                 "the normalization differs");
    }
  }

  SECTION("encodingPoints")
  {
    INFO("--encodingPoints (two-set encoding): blocks with more than one "
         "sample point are written at the encoding points; degree-0 blocks "
         "(one sample point) keep the default encoding times the power of 2 "
         "that brings their largest |entry| to the median of the re-encoded "
         "blocks' (an equivalent constraint), and the objective is "
         "unchanged.");
    // dfibo: 98 blocks, 48 of degree 0 (with poles) and 50 with four sample
    // points.  two_set/pmp.json: a scalar block of degree 6 and a 2x2 block
    // of degree 4 (with poles), a constant block without poles (its one
    // sample point is x = 0) and a degree-1 block.
    struct Input
    {
      std::string name;
      fs::path path;
      size_t num_degree_0, num_reencoded;
    };
    const Input input = GENERATE(
      Input{"dfibo",
            Test_Config::test_data_dir / "end-to-end_tests"
              / "dfibo-0-0-j=3-c=3.0000-d=3-s=6" / "input" / "pmp.xml",
            48, 50},
      Input{"two_set", Test_Config::test_data_dir / "pmp2sdp" / "two_set"
                         / "pmp.json",
            1, 3});
    CAPTURE(input.name);
    Test_Util::Test_Case_Runner runner("pmp2sdp/encodingPoints/"
                                       + input.name);
    std::map<std::string, fs::path> sdp_paths;
    for(const std::string rule :
        {"prefactorMatched", "functionalMatched", "chebyshev"})
      {
        Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
        args["--input"] = input.path.string();
        sdp_paths[rule] = runner.output_dir / (rule + ".sdp");
        args["--output"] = sdp_paths[rule].string();
        args["--outputFormat"] = "json";
        args["--encodingPoints"] = rule;
        runner.create_nested(rule).mpi_run(
          {Test_Config::program("pmp2sdp"), args});
      }

    using namespace Test_Util::REQUIRE_Equal;
    Float_Binary_Precision prec(precision, diff_precision);
    const Parse_SDP sdp_default(sdp_paths.at("prefactorMatched"),
                                runner.create_nested("parse-default"));
    for(const std::string rule : {"functionalMatched", "chebyshev"})
      DYNAMIC_SECTION(rule)
      {
        const Parse_SDP sdp(sdp_paths.at(rule),
                            runner.create_nested("parse-" + rule));
        DIFF(sdp.control.num_blocks, sdp_default.control.num_blocks);
        DIFF(sdp.objectives.constant, sdp_default.objectives.constant);
        DIFF(sdp.objectives.b, sdp_default.objectives.b);
        // log2 of the largest |entry| of B and c
        const auto log2_max = [](const Float_Matrix &B,
                                 const Float_Vector &c) {
          Float m = 0;
          for(const auto &x : c)
            m = std::max(m, El::Abs(x));
          for(int j = 0; j < B.Width(); ++j)
            for(int i = 0; i < B.Height(); ++i)
              m = std::max(m, El::Abs(B.CRef(i, j)));
          REQUIRE(m > Float(0));
          return static_cast<double>(log2(to_Boost_Float(m)));
        };
        std::vector<double> reencoded_scales;
        for(int block = 0; block < sdp.control.num_blocks; ++block)
          if(sdp.block_info.at(block).num_points > 1)
            reencoded_scales.push_back(
              log2_max(sdp.block_data.at(block).constraint_matrix,
                       sdp.block_data.at(block).constraint_constants));
        std::sort(reencoded_scales.begin(), reencoded_scales.end());
        const size_t n = reencoded_scales.size();
        REQUIRE(n > 0);
        const double median
          = n % 2 == 1
              ? reencoded_scales[n / 2]
              : (reencoded_scales[n / 2 - 1] + reencoded_scales[n / 2]) / 2;
        CAPTURE(median);
        size_t num_degree_0 = 0, num_reencoded = 0;
        for(int block = 0; block < sdp.control.num_blocks; ++block)
          {
            CAPTURE(block);
            const auto &info = sdp.block_info.at(block);
            const auto &data = sdp.block_data.at(block);
            const auto &data_default = sdp_default.block_data.at(block);
            DIFF(info.dim, sdp_default.block_info.at(block).dim);
            DIFF(info.num_points, sdp_default.block_info.at(block).num_points);
            if(info.num_points == 1)
              {
                ++num_degree_0;
                DIFF(data.bilinear_bases_even,
                     data_default.bilinear_bases_even);
                DIFF(data.bilinear_bases_odd, data_default.bilinear_bases_odd);
                // the default's rows times 2^e, e the integer nearest to
                // median - log2(the default's largest |entry| / b^2), b the
                // block's bilinear basis (1x1)
                REQUIRE(data_default.bilinear_bases_even.Height() == 1);
                REQUIRE(data_default.bilinear_bases_even.Width() == 1);
                const double log2_b2 = static_cast<double>(
                  2
                  * log2(abs(to_Boost_Float(
                    data_default.bilinear_bases_even.CRef(0, 0)))));
                const double before
                  = log2_max(data_default.constraint_matrix,
                             data_default.constraint_constants)
                    - log2_b2;
                const long e = std::lround(median - before);
                CAPTURE(before, log2_b2, e);
                REQUIRE(std::abs(log2_max(data.constraint_matrix,
                                          data.constraint_constants)
                                 - log2_b2 - median)
                        <= 0.5 + 1e-6);
                Float factor = 1;
                for(long k = 0; k < std::abs(e); ++k)
                  {
                    if(e > 0)
                      factor *= 2;
                    else
                      factor /= 2;
                  }
                Float_Vector c_scaled = data_default.constraint_constants;
                for(auto &x : c_scaled)
                  x *= factor;
                Float_Matrix B_scaled = data_default.constraint_matrix;
                for(int j = 0; j < B_scaled.Width(); ++j)
                  for(int i = 0; i < B_scaled.Height(); ++i)
                    B_scaled.Set(i, j, B_scaled.CRef(i, j) * factor);
                DIFF(data.constraint_constants, c_scaled);
                DIFF(data.constraint_matrix, B_scaled);
              }
            else
              {
                // the rows are at other points: c differs from the default's
                ++num_reencoded;
                REQUIRE(data.constraint_constants.size()
                        == data_default.constraint_constants.size());
                bool differs = false;
                for(size_t i = 0; i < data.constraint_constants.size(); ++i)
                  {
                    const auto &x = data.constraint_constants.at(i);
                    const auto &y = data_default.constraint_constants.at(i);
                    if(El::Abs(x - y) > El::BigFloat("1e-20")
                                          * (El::Abs(x) + El::Abs(y)))
                      differs = true;
                  }
                REQUIRE(differs);
              }
          }
        REQUIRE(num_degree_0 == input.num_degree_0);
        REQUIRE(num_reencoded == input.num_reencoded);
      }
  }

  SECTION("sampledValues")
  {
    INFO("A PMP block may give its polynomials by their values at its sample "
         "points (sampledValues) instead of their coefficients. "
         "test/data/pmp2sdp/sampled: two_set/pmp.json with explicit "
         "samplePoints, once by polynomials and once by their exact values "
         "there (make_fixtures.py). The two SDPs must agree to the diff "
         "precision.");
    const auto data_dir = Test_Config::test_data_dir / "pmp2sdp" / "sampled";
    const int num_procs = GENERATE(1, 2);
    Test_Util::Test_Case_Runner runner("pmp2sdp/sampledValues/np="
                                       + std::to_string(num_procs));
    std::map<std::string, fs::path> sdp_paths;
    for(const std::string name : {"polynomials", "sampled"})
      {
        Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
        args["--input"] = (data_dir / (name + ".json")).string();
        sdp_paths[name] = runner.output_dir / (name + ".sdp");
        args["--output"] = sdp_paths[name].string();
        args["--outputFormat"] = "json";
        runner.create_nested(name).mpi_run(
          {Test_Config::program("pmp2sdp"), args}, num_procs);
      }
    Test_Util::REQUIRE_Equal::diff_sdp(
      sdp_paths.at("sampled"), sdp_paths.at("polynomials"), precision,
      diff_precision, runner.create_nested("diff"));
  }

  SECTION("sampledValues require coefficients for pmp2functions")
  {
    Test_Util::Test_Case_Runner runner("pmp2sdp/sampled-functions");
    const auto input = Test_Config::test_data_dir / "pmp2sdp" / "sampled"
                       / "sampled.json";
    const auto output = runner.output_dir / "functions.json";
    runner.run({Test_Config::program("pmp2functions"),
                {std::to_string(precision), input, output}},
               1, "pmp2functions requires polynomial coefficients");
    REQUIRE_FALSE(fs::exists(output));
  }

  SECTION("assembled part")
  {
    INFO("A part given by a part binding (.bind3.json, docs/Assembled_Parts.md):"
         " test/data/pmp2sdp/assembled, a 1x1 part of three slots assembled "
         "from three stored files (one function at one node, one at two "
         "nodes with weights 3/4 and 1/4, missing one of the prefactor's "
         "poles). Its SDP must be that of expected.json, the same part's "
         "polynomials computed exactly by make_fixture.py.");
    const auto data_dir
      = fs::absolute(Test_Config::test_data_dir / "pmp2sdp" / "assembled");
    const int num_procs = GENERATE(1, 2);
    Test_Util::Test_Case_Runner runner("pmp2sdp/assembled/np="
                                       + std::to_string(num_procs));
    // the binding names its files by absolute paths
    std::string binding;
    {
      std::ifstream is(data_dir / "part.bind3.json.in");
      binding.assign(std::istreambuf_iterator<char>(is),
                     std::istreambuf_iterator<char>());
      for(size_t pos; (pos = binding.find("@DIR@")) != std::string::npos;)
        binding.replace(pos, 5, data_dir.string());
    }
    fs::create_directories(runner.output_dir);
    const auto binding_path = runner.output_dir / "part.bind3.json";
    std::ofstream(binding_path) << binding;
    const auto nsv_path = runner.output_dir / "input.nsv";
    {
      std::ofstream nsv(nsv_path, std::ios::binary);
      nsv << (data_dir / "objective.json").string() << '\0'
          << binding_path.string() << '\0';
    }
    std::map<std::string, fs::path> sdp_paths;
    for(const auto &[name, input] :
        std::vector<std::pair<std::string, fs::path>>{
          {"assembled", nsv_path}, {"expected", data_dir / "expected.json"}})
      {
        Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
        args["--input"] = input.string();
        sdp_paths[name] = runner.output_dir / (name + ".sdp");
        args["--output"] = sdp_paths[name].string();
        args["--outputFormat"] = "json";
        runner.create_nested(name).mpi_run(
          {Test_Config::program("pmp2sdp"), args}, num_procs);
      }
    Test_Util::REQUIRE_Equal::diff_sdp(
      sdp_paths.at("assembled"), sdp_paths.at("expected"), precision,
      diff_precision, runner.create_nested("diff"));
  }

  SECTION("reducedPrefactorNodesAtInfinity")
  {
    INFO("Every polynomial is P = Pi_dropped * S with deg S = d, so the "
         "reduced numerator P / Pi_dropped is a polynomial of degree d and "
         "conditions at infinity must give the same SDP as plain "
         "interpolation.");
    auto data_dir = Test_Config::test_data_dir / "pmp2sdp" / "nodes-at-infinity";
    auto input = (data_dir / "pmp.json").string();

    Test_Util::Test_Case_Runner runner("pmp2sdp/nodes-at-infinity");
    Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
    args["--input"] = input;
    args["--maxNumPoles"] = "2";
    args["--outputFormat"] = "json";
    const auto plain_sdp = runner.output_dir / "sdp-plain";
    args["--output"] = plain_sdp.string();
    runner.create_nested("plain").mpi_run({Test_Config::program("pmp2sdp"), args});

    for(const std::string num_nodes : {"1", "2", "5"})
      DYNAMIC_SECTION("M=" << num_nodes)
      {
        auto nested = runner.create_nested("M=" + num_nodes);
        Test_Util::Test_Case_Runner::Named_Args_Map args_inf(args);
        args_inf["--reducedPrefactorNodesAtInfinity"] = num_nodes;
        const auto sdp = nested.output_dir / "sdp";
        args_inf["--output"] = sdp.string();
        nested.create_nested("run").mpi_run({Test_Config::program("pmp2sdp"), args_inf});
        Test_Util::REQUIRE_Equal::diff_sdp(sdp, plain_sdp, precision,
                                           diff_precision,
                                           nested.create_nested("diff"));
      }
  }

  SECTION("reducedPrefactorNodesAtInfinity on a generic PMP")
  {
    INFO("On SingletScalar_cT_test_nmax6 with --maxNumPoles 14 (blocks have "
         "11 to 17 poles), the nodes at infinity must change the blocks "
         "whose poles were reduced, and leave the others byte-identical.");
    const auto input = Test_Config::test_data_dir / "end-to-end_tests"
                       / "SingletScalar_cT_test_nmax6"
                       / "primal_dual_optimal" / "input" / "pmp.nsv";
    Test_Util::Test_Case_Runner runner("pmp2sdp/nodes-at-infinity-generic");
    Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
    args["--input"] = input.string();
    args["--precision"] = "768";
    args["--maxNumPoles"] = "14";
    const auto plain_sdp = runner.output_dir / "sdp-plain";
    args["--output"] = plain_sdp.string();
    runner.create_nested("plain").mpi_run({Test_Config::program("pmp2sdp"), args});
    args["--reducedPrefactorNodesAtInfinity"] = "2";
    const auto inf_sdp = runner.output_dir / "sdp-inf";
    args["--output"] = inf_sdp.string();
    runner.create_nested("M=2").mpi_run({Test_Config::program("pmp2sdp"), args});

    auto read = [](const fs::path &path) {
      std::ifstream is(path, std::ios::binary);
      REQUIRE(is.good());
      return std::string(std::istreambuf_iterator<char>(is), {});
    };
    // A block changes iff its poles were reduced (pmp_info.json: fewer
    // reducedPrefactor poles than prefactor poles)
    std::map<size_t, bool> reduced;
    {
      rapidjson::Document doc;
      const auto text = read(plain_sdp / "pmp_info.json");
      doc.Parse(text.c_str());
      REQUIRE(!doc.HasParseError());
      REQUIRE(doc.IsArray());
      for(const auto &block : doc.GetArray())
        reduced[block["index"].GetUint64()]
          = block["reducedPrefactor"]["poles"].Size()
            < block["prefactor"]["poles"].Size();
    }
    size_t num_changed = 0, num_same = 0, num_reduced = 0;
    for(const auto &[index, is_reduced] : reduced)
      num_reduced += is_reduced;
    for(const auto &entry : fs::directory_iterator(plain_sdp))
      {
        const auto name = entry.path().filename().string();
        CAPTURE(name);
        if(name == "control.json")
          continue;
        const bool same = read(entry.path()) == read(inf_sdp / name);
        if(name.rfind("block_data_", 0) == 0)
          {
            const size_t index = std::stoul(name.substr(11));
            REQUIRE(reduced.count(index) == 1);
            REQUIRE(same == !reduced.at(index));
            (same ? num_same : num_changed) += 1;
          }
        else if(name != "pmp_info.json")
          // block_info_*, objectives, normalization: unchanged
          REQUIRE(same);
      }
    CAPTURE(num_changed);
    CAPTURE(num_same);
    REQUIRE(num_changed == num_reduced);
    REQUIRE(num_changed > 0);
    REQUIRE(num_same > 0);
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
        std::ofstream os(sdp_temp_dir / "some_file.json");
        os << "some data";
      }

      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input;
      args["--output"] = sdp_dir.string();
      // We allow pmp2sdp to overwrite exsiting sdp_temp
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

    SECTION("cannot_write_zip")
    {
      INFO("Prohibit output sdp.zip from writing and check that pmp2sdp "
           "fails:");
      const Test_Util::Test_Case_Runner runner("pmp2sdp/cannot_write_zip");
      fs::create_directories(runner.output_dir);

      auto sdp_readonly_zip = runner.output_dir / "sdp.readonly.zip";
      std::ofstream os(sdp_readonly_zip);
      os << "INVALID ZIP";
      permissions(sdp_readonly_zip, fs::perms::others_read);

      Test_Util::Test_Case_Runner::Named_Args_Map args(default_args);
      args["--input"] = input;
      args["--output"] = sdp_readonly_zip.string();
      args["--zip"] = "";
      // We allow pmp2sdp to overwrite exsiting sdp
      runner.mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs, 0,
                     "exists and will be overwritten");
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
      auto sdp_path = (runner.output_dir / "sdp").string();
      args["--output"] = sdp_path;

      auto sdp_invalid_zip = (runner.output_dir / "sdp.invalid.zip").string();
      runner.mpi_run({Test_Config::program("pmp2sdp"), args}, num_procs, 1,
                     "No such file");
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
                     "Found different objective vectors in input files:");
    }
  }
}
