#include "integration_tests/common.hxx"
#include "integration_tests/util/Float.hxx"
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>
#include <rapidjson/ostreamwrapper.h>
#include <rapidjson/writer.h>
#include <fstream>
#include <string>

namespace Sdpb
{
using Test_Util::REQUIRE_Equal::diff;

TEST_CASE("approx_objective")
{
  INFO("The 1d problem, maximize -b*y s.t. 1 + a*x^4 + y*(x^2 + q*x^4) >= 0, "
       "has the exact solution f(a,b,q) = 2*b*(sqrt(q^2 + a) - q). From its "
       "solution at a=b=1, q=1/12, approx_objective must give the first "
       "terms of the Taylor series for a=b=1.4, q=1/12+0.004.");
  const Test_Util::Test_Case_Runner runner("approx_objective");
  const int num_procs = 2;
  const auto &test_data_dir = Test_Config::test_data_dir;
  const auto example = test_data_dir / "end-to-end_tests" / "1d-old-sampling";
  // Convert both problems with records. The archived SDP has none.
  const auto sdp = runner.output_dir / "base_sdp";
  runner.create_nested("base-pmp2sdp")
    .mpi_run(
      {Test_Config::program("pmp2sdp"),
       {{"--input", example / "input" / "pmp.xml"},
        {"--output", sdp},
        {"--outputFormat", "json"}, // wrong_base edits individual coefficients
        {"--precision", "1024"}}},
      num_procs);
  const auto new_sdp = runner.output_dir / "new_sdp";
  runner.create_nested("pmp2sdp").mpi_run(
    {Test_Config::program("pmp2sdp"),
     {{"--input",
       test_data_dir / "approx_objective" / "test_approx_objective.xml"},
      {"--output", new_sdp},
      {"--precision", "1024"}}},
    num_procs);

  const Float_Binary_Precision precision(1024, 50);
  const Float q = Float(1) / Float(12);
  const Float da("0.4"), db("0.4"), dq("0.004");
  // s = sqrt(q^2 + a), its first and second derivatives along (da,db,dq)
  const Float s = El::Sqrt(q * q + Float(1));
  const Float s_1 = (2 * q * dq + da) / (2 * s);
  const Float s_2 = (dq * dq - s_1 * s_1) / s;
  const Float f = 2 * (s - q);
  const Float df = 2 * db * (s - q) + 2 * (s_1 - dq);
  const Float ddf = 2 * db * (s_1 - dq) + s_2;

  const auto read_result = [](const Test_Util::Test_Case_Runner &approx) {
    std::ifstream is(approx.stdout_path);
    rapidjson::IStreamWrapper wrapper(is);
    rapidjson::Document document;
    // The runner appends the command line and stderr after the JSON
    document.ParseStream<rapidjson::kParseStopWhenDoneFlag>(wrapper);
    REQUIRE(!document.HasParseError());
    REQUIRE(document.IsArray());
    return document;
  };
  const auto program = Test_Config::program("approx_objective");
  // The existing 768-bit solution predates out.json and has only x and y.
  const auto old = runner.create_nested("old-text");
  const auto archived = example / "output";
  old.mpi_run(Command(program, {{"--sdp", archived / "sdp"},
                                {"--newSdp", archived / "sdp"},
                                {"--solutionDir", archived / "out"},
                                {"--precision", "768"}})
                + "--linear",
              1);
  DIFF(Float(read_result(old)[0]["objective"].GetString()), f);

  const auto list = runner.output_dir / "inputs.nsv";
  // Paths are relative to the list. The second perturbation is zero.
  std::ofstream(list) << new_sdp.filename().string() << '\0'
                      << std::filesystem::absolute(sdp).string();

  for(const std::string mode : {"reduced", "full"})
    {
      CAPTURE(mode);
      const auto solution_dir = runner.output_dir / mode;
      // Solve on one process and read the text files in a fresh process
      // group. Where available, exercise a process with no blocks.
      runner.create_nested(mode + "-sdpb")
        .mpi_run({Test_Config::program("sdpb"),
                  {{"--sdpDir", sdp},
                   {"--outDir", solution_dir},
                   {"--checkpointDir", runner.output_dir / ("ck-" + mode)},
                   {"--writeSolution", "x,y,X,Y"},
                   {"--searchDirectionPrecision", mode},
                   // The error of dd_objective is about (duality gap)^(1/4).
                   {"--dualityGapThreshold", "1e-60"},
                   {"--precision", "1024"}}},
                 1);
      if(mode == "full")
        std::ofstream(solution_dir / "block_timings") << "1\n";
      // A stale cache from an older run must never be used.
      std::ofstream(solution_dir / "Q_cholesky.txt") << "unreadable";
      const Command command(program, {{"--sdp", sdp},
                                      {"--newSdp", list},
                                      {"--solutionDir", solution_dir},
                                      {"--precision", "1024"}});
      const auto approx = runner.create_nested(mode + "-quadratic");
      approx.mpi_run(command,
                     std::min(num_procs, Test_Config::max_sdpb_processes));
      const auto results = read_result(approx);
      REQUIRE(results.Size() == 2);
      const auto get
        = [&](const char *key) { return Float(results[0][key].GetString()); };
      DIFF(get("d_objective"), df);
      DIFF(get("dd_objective"), ddf);
      DIFF(get("objective"), f + df + ddf);
      DIFF(Float(results[1]["objective"].GetString()), f);
      if(mode == "full")
        continue;

      // Alter only one coefficient in a copy of the base each time.
      const auto wrong_base = [&](const std::string &key,
                                  const std::string &error) {
        const auto changed = runner.output_dir / ("changed-" + key);
        std::filesystem::copy(sdp, changed,
                              std::filesystem::copy_options::recursive);
        const auto path
          = changed / (key == "b" ? "objectives.json" : "block_data_0.json");
        rapidjson::Document doc;
        {
          std::ifstream input(path);
          rapidjson::IStreamWrapper stream(input);
          doc.ParseStream(stream);
          REQUIRE_FALSE(doc.HasParseError());
        }
        auto &first = doc[key.c_str()][0];
        (key == "B" ? first[0] : first).SetString("2");
        {
          std::ofstream output(path);
          rapidjson::OStreamWrapper stream(output);
          rapidjson::Writer<rapidjson::OStreamWrapper> writer(stream);
          REQUIRE(doc.Accept(writer));
        }
        runner.create_nested("wrong-" + key)
          .mpi_run({program,
                    {{"--sdp", changed},
                     {"--newSdp", sdp},
                     {"--solutionDir", solution_dir},
                     {"--precision", "1024"}}},
                   1, 1, error + " inconsistent");
      };
      wrong_base("b", "dualObjective");
      wrong_base("B", "primalError (b - B^T x)");
      wrong_base("c", "primalObjective");
      REQUIRE(std::filesystem::remove(solution_dir / "X_matrix_0.txt"));
      runner.create_nested("missing-X")
        .mpi_run(command, 1, 1, "X_matrix_0.txt");
      const auto linear = runner.create_nested("linear");
      linear.mpi_run(command + "--linear", 1);
      const auto first_order = read_result(linear);
      REQUIRE(first_order.Size() == 2);
      REQUIRE_FALSE(first_order[0].HasMember("dd_objective"));
      DIFF(Float(first_order[0]["objective"].GetString()), f + df);

      std::ofstream(solution_dir / "out.txt")
        << "terminateReason = \"max iterations exceeded\";\n";
      runner.create_nested("not-optimal")
        .mpi_run(command + "--linear", 1, 1, "Expected a primal-dual optimum");
    }
}
}
