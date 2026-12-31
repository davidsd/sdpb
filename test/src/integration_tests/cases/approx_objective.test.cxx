#include "integration_tests/common.hxx"
#include "integration_tests/util/Float.hxx"
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>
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
  const auto sdp = test_data_dir / "end-to-end_tests" / "1d-old-sampling"
                   / "output" / "sdp";
  const auto new_sdp = runner.output_dir / "new_\"sdp\"";
  runner.create_nested("pmp2sdp").mpi_run(
    {Test_Config::program("pmp2sdp"),
     {{"--input",
       test_data_dir / "approx_objective" / "test_approx_objective.xml"},
      {"--output", new_sdp},
      {"--precision", "1024"}}},
    num_procs);

  const auto solution_dir = runner.output_dir / "out";
  runner.create_nested("sdpb").mpi_run(
    {Test_Config::program("sdpb"),
     {{"--sdpDir", sdp},
      {"--outDir", solution_dir},
      {"--checkpointDir", runner.output_dir / "ck"},
      {"--writeSolution", "x,y,X,Y"},
      // The error of dd_objective is about (duality gap)^(1/4)
      {"--dualityGapThreshold", "1e-60"},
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

  for(const std::string name : {"default_costs", "block_timings"})
    DYNAMIC_SECTION(name)
    {
      if(name == "block_timings")
        std::ofstream(solution_dir / "block_timings") << "1\n";
      const auto approx = runner.create_nested(name);
      approx.mpi_run({Test_Config::program("approx_objective"),
                      {{"--sdp", sdp},
                       {"--newSdp", new_sdp},
                       {"--solutionDir", solution_dir},
                       {"--precision", "1024"}}},
                     num_procs);
      std::ifstream is(approx.stdout_path);
      rapidjson::IStreamWrapper wrapper(is);
      rapidjson::Document document;
      // The runner appends the command line and stderr after the JSON
      document.ParseStream<rapidjson::kParseStopWhenDoneFlag>(wrapper);
      REQUIRE(!document.HasParseError());
      REQUIRE(document.Size() == 1);
      REQUIRE(document[0]["path"].GetString() == new_sdp.string());
      const auto get
        = [&](const char *key) { return Float(document[0][key].GetString()); };
      DIFF(get("d_objective"), df);
      DIFF(get("dd_objective"), ddf);
      DIFF(get("objective"), f + df + ddf);
    }
}
}
