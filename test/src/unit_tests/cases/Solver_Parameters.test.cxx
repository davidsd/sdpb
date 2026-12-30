#include "sdpb/sdp_solve/Solver_Parameters.hxx"
#include "test_util/diff.hxx"
#include "unit_tests/util/environment.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <boost/program_options.hpp>

#include <limits>
#include <string>
#include <vector>

namespace Sdpb
{
using Test_Util::REQUIRE_Equal::diff;

namespace
{
void parse(Solver_Parameters &parameters, const std::vector<std::string> &args)
{
  namespace po = boost::program_options;
  po::variables_map variables;
  po::store(po::command_line_parser(args).options(parameters.options()).run(),
            variables);
  po::notify(variables);
}
}

TEST_CASE("Solver_Parameters")
{
  INFO("The defaults don't need a command line, and options() starts from "
       "the current values.");
  const auto &env = Test_Util::environment();
  Solver_Parameters parameters(env);

  SECTION("defaults")
  {
    CHECK(parameters.precision == 400);
    CHECK(parameters.max_iterations == 500);
    CHECK(parameters.max_runtime == std::numeric_limits<int64_t>::max());
    CHECK(parameters.checkpoint_interval == 3600);
    CHECK(parameters.max_memory.str == "70%");
    CHECK(!parameters.find_primal_feasible);
    CHECK(!parameters.find_dual_feasible);
    CHECK(!parameters.detect_primal_feasible_jump);
    CHECK(!parameters.detect_dual_feasible_jump);
    CHECK(parameters.search_direction_precision
          == Search_Direction_Precision::reduced);
    CHECK(parameters.checkpoint_in.empty());
    CHECK(parameters.checkpoint_out.empty());
    DIFF(parameters.duality_gap_threshold, BigFloat("1e-30", 10));
    DIFF(parameters.primal_error_threshold, BigFloat("1e-30", 10));
    DIFF(parameters.dual_error_threshold, BigFloat("1e-30", 10));
    DIFF(parameters.initial_matrix_scale_primal, BigFloat("1e20", 10));
    DIFF(parameters.initial_matrix_scale_dual, BigFloat("1e20", 10));
    DIFF(parameters.feasible_centering_parameter, BigFloat("0.1", 10));
    DIFF(parameters.infeasible_centering_parameter, BigFloat("0.3", 10));
    DIFF(parameters.step_length_reduction, BigFloat("0.9", 10));
    DIFF(parameters.max_complementarity, BigFloat("1e100", 10));
    DIFF(parameters.min_primal_step, BigFloat(0));
    DIFF(parameters.min_dual_step, BigFloat(0));
  }

  SECTION("no memory available")
  {
    Solver_Parameters limited(String_To_Memory_Limit_Translator(0));
    CHECK_THROWS_WITH(
      limited.max_memory.limit_or_infinite(),
      Catch::Matchers::ContainsSubstring("Supply a limit in bytes"));
    CHECK_THROWS(parse(limited, {}));
    parse(limited, {"--maxMemory", "4096B"});
    CHECK(limited.max_memory.limit_or_infinite() == 4096);
    parse(limited, {"--maxMemory", "0"});
    CHECK(limited.max_memory.limit_or_infinite()
          == std::numeric_limits<size_t>::max());
  }

  SECTION("only explicit zero disables the limit")
  {
    for(const auto value :
        {"", "bad", "0bad", "-1", "0.5B", "1B junk", "0 % junk", "1e-9999",
         "1e9999", "nan", "inf", "18446744073709551616B"})
      {
        CAPTURE(value);
        CHECK_THROWS(parse(parameters, {"--maxMemory", value}));
      }
    const String_To_Memory_Limit_Translator memory(1);
    CHECK_THROWS(memory.from_string("70%"));
    CHECK(memory.from_string("0%").limit_or_infinite()
          == std::numeric_limits<size_t>::max());
    CHECK(memory.from_string("0.5 KiB").limit_or_infinite() == 512);
  }

  SECTION("options")
  {
    parameters.max_iterations = 7;
    parameters.find_dual_feasible = true;
    parameters.step_length_reduction = BigFloat("0.6", 10);
    parameters.max_memory
      = parameters.memory_limit_translator.from_string("3G");
    parse(parameters, {"--dualErrorThreshold", "1e-10"});
    CHECK(parameters.max_iterations == 7);
    CHECK(parameters.find_dual_feasible);
    DIFF(parameters.step_length_reduction, BigFloat("0.6", 10));
    CHECK(parameters.max_memory.str == "3G");
    CHECK(parameters.max_memory.bytes == size_t(3) << 30);
    DIFF(parameters.dual_error_threshold, BigFloat("1e-10", 10));
    CHECK(parameters.checkpoint_interval == 3600);
  }

  SECTION("searchDirectionPrecision")
  {
    const std::string option = "--searchDirectionPrecision";
    parse(parameters, {option, "full"});
    CHECK(parameters.search_direction_precision
          == Search_Direction_Precision::full);
    // The default is the current value
    parse(parameters, {});
    CHECK(parameters.search_direction_precision
          == Search_Direction_Precision::full);
    parse(parameters, {option, "reduced"});
    CHECK(parameters.search_direction_precision
          == Search_Direction_Precision::reduced);
    using Catch::Matchers::ContainsSubstring;
    CHECK_THROWS_WITH(parse(parameters, {option, "128"}),
                      ContainsSubstring("'reduced' or 'full'"));
  }
}
}
