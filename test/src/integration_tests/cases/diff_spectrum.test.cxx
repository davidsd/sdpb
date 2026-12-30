#include "integration_tests/common.hxx"
#include "integration_tests/util/Float.hxx"
#include "integration_tests/util/json.hxx"

#include <rapidjson/istreamwrapper.h>
#include <rapidjson/ostreamwrapper.h>
#include <rapidjson/writer.h>

#include <fstream>
#include <sstream>

namespace Sdpb
{
using namespace Test_Util;
namespace fs = std::filesystem;

namespace
{
constexpr int precision = 768;

// Adds to a number that is written as a string
void add(rapidjson::Value &value, const Float &change,
         rapidjson::Document::AllocatorType &allocator)
{
  std::ostringstream os;
  os.precision(precision / 3);
  os << Json::parse_Float(value) + change;
  value.SetString(os.str().c_str(), allocator);
}
}

// The end-to-end tests compare spectra with find_spectrum_difference()
TEST_CASE("find_spectrum_difference")
{
  const Float_Binary_Precision float_precision(precision, precision);
  const auto stored = Test_Config::test_data_dir / "end-to-end_tests"
                      / "SingletScalar_cT_test_nmax6" / "primal_dual_optimal"
                      / "output" / "spectrum.json";
  rapidjson::Document document;
  {
    std::ifstream is(stored);
    rapidjson::IStreamWrapper wrapper(is);
    document.ParseStream(wrapper);
  }
  auto &allocator = document.GetAllocator();

  // The last block that has zeros, and its last zero
  auto blocks = document.GetArray();
  size_t index = blocks.Size();
  do
    {
      REQUIRE(index > 0);
      --index;
  } while(blocks[index]["zeros"].Empty());
  auto &block = blocks[index];
  auto &zero = block["zeros"][block["zeros"].Size() - 1];
  auto &lambda = zero["lambda"][0][0];
  Float max_lambda = 0;
  for(const auto &vector : zero["lambda"].GetArray())
    for(const auto &x : Json::parse_Float_Vector(vector))
      max_lambda = Max(max_lambda, Abs(x));
  const Float zero_scale = Max(Float(1), Abs(Json::parse_Float(zero["zero"])));

  std::string name, expected;
  SECTION("agree")
  {
    name = "agree";
    add(zero["zero"], Float("1e-32") * zero_scale, allocator);
    add(lambda, Float("1e-22") * max_lambda, allocator);
    add(block["error"], Float("1e-32"), allocator);
  }
  SECTION("zero")
  {
    name = expected = "zero";
    add(zero["zero"], Float("1e-25") * zero_scale, allocator);
  }
  SECTION("lambda")
  {
    name = expected = "lambda";
    add(lambda, Float("1e-15") * max_lambda, allocator);
  }
  SECTION("error")
  {
    name = expected = "error";
    add(block["error"], Float("1e-25"), allocator);
  }
  SECTION("missing_zero")
  {
    name = "missing_zero";
    expected = "number of zeros";
    block["zeros"].PopBack();
  }

  const Test_Case_Runner runner("find_spectrum_difference/" + name);
  fs::create_directories(runner.output_dir);
  const auto changed = runner.output_dir / "spectrum.json";
  {
    std::ofstream os(changed);
    rapidjson::OStreamWrapper wrapper(os);
    rapidjson::Writer<rapidjson::OStreamWrapper> writer(wrapper);
    document.Accept(writer);
  }

  const auto difference
    = REQUIRE_Equal::find_spectrum_difference(changed, stored, precision);
  CAPTURE(difference);
  if(expected.empty())
    REQUIRE(difference.empty());
  else
    REQUIRE(difference.find(", " + expected) != std::string::npos);
}
}
