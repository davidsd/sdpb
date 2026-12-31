#include "integration_tests/common.hxx"

#include <filesystem>

namespace Sdpb
{
namespace fs = std::filesystem;

TEST_CASE("pmp2functions")
{
  const Test_Util::Test_Case_Runner runner("pmp2functions");
  constexpr int precision = 128;
  // TODO use input from "1d" and update output
  const fs::path pmp_json = Test_Config::test_data_dir / "end-to-end_tests"
                            / "1d-old-sampling" / "input" / "pmp.json";
  const auto functions_json = runner.output_dir / "functions.json";

  // TODO allow running pmp2functions in parallel
  runner.run({Test_Config::program("pmp2functions"),
              {std::to_string(precision), pmp_json, functions_json}});
  Test_Util::REQUIRE_Equal::diff_functions_json(
    functions_json, runner.data_dir / "functions_orig.json", precision,
    precision / 2);
}
}
