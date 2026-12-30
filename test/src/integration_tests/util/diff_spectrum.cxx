#include "diff.hxx"

#include "Float.hxx"
#include "json.hxx"

#include <algorithm>
#include <stdexcept>
#include <catch2/catch_amalgamated.hpp>

#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>

namespace Sdpb
{
namespace fs = std::filesystem;
using namespace Test_Util;

// Parser classes
// TODO replace them with faster parsers from SDPB
// These parsers use DOM, which is simpler but slower in comparison to SAX
namespace
{
struct Zero
{
  Float zero;
  std::vector<Float_Vector> lambda;
};
struct Zeros
{
  std::vector<Zero> zeros;
  Float error;
  fs::path block_path;
};

struct Parse_Spectrum_Json : boost::noncopyable
{
  std::vector<Zeros> zeros_array;

  explicit Parse_Spectrum_Json(const fs::path &path)
  {
    CAPTURE(path);
    REQUIRE(exists(path));
    std::ifstream is(path);
    rapidjson::IStreamWrapper wrapper(is);
    rapidjson::Document document;
    document.ParseStream(wrapper);

    for(const auto &item : document.GetArray())
      {
        Zeros zeros;
        zeros.block_path = item["block_path"].GetString();
        for(const auto &z : item["zeros"].GetArray())
          {
            Zero zero;
            zero.zero = Json::parse_Float(z["zero"]);
            for(const auto &eigenvector : z["lambda"].GetArray())
              {
                zero.lambda.push_back(Json::parse_Float_Vector(eigenvector));
              }
            zeros.zeros.emplace_back(zero);
          }
        zeros.error = Json::parse_Float(item["error"]);
        zeros_array.emplace_back(zeros);
      }
  }
};

using Test_Util::REQUIRE_Equal::diff;

void diff(const Zero &a, const Zero &b)
{
  CAPTURE(a.zero, b.zero, a.lambda, b.lambda);
  using Test_Util::REQUIRE_Equal::equal_floats;
  if(!equal_floats(a.zero, b.zero))
    throw std::runtime_error("Different spectrum zeros");
  const auto same_vector = [](const Float_Vector &x, const Float_Vector &y) {
    return std::equal(x.begin(), x.end(), y.begin(), y.end(),
                      equal_floats<Float>);
  };
  if(!std::equal(a.lambda.begin(), a.lambda.end(), b.lambda.begin(),
                 b.lambda.end(), same_vector))
    throw std::runtime_error("Different spectrum couplings");
}
void diff(const Zeros &a, const Zeros &b, const bool check_block_path)
{
  DIFF(a.zeros, b.zeros);
  DIFF(a.error, b.error);
  if(check_block_path)
    DIFF(a.block_path, b.block_path);
}
}

TEST_CASE("spectrum comparison identifies the changed field")
{
  const Float_Binary_Precision precision(256, 80);
  const Zeros original{{{Float(2), {{Float(1)}}}}, Float(0), "block"};
  CHECK_NOTHROW(diff(original, original, true));
  auto changed = original;
  changed.zeros.front().zero = Float(3);
  CHECK_THROWS_WITH(diff(original, changed, true), "Different spectrum zeros");
  changed = original;
  changed.zeros.front().lambda.front().front() = Float(3);
  CHECK_THROWS_WITH(diff(original, changed, true),
                    "Different spectrum couplings");
}

// Implementation
namespace Test_Util::REQUIRE_Equal
{
void diff_spectrum(const fs::path &a_json, const fs::path &b_json,
                   unsigned int input_precision, unsigned int diff_precision,
                   bool check_block_path)
{
  INFO("diff spectrum output");
  REQUIRE(a_json != b_json);
  CAPTURE(a_json);
  CAPTURE(b_json);
  Float_Binary_Precision prec(input_precision, diff_precision);
  Parse_Spectrum_Json a(a_json);
  Parse_Spectrum_Json b(b_json);
  DIFF(a.zeros_array.size(), b.zeros_array.size());
  for(size_t i = 0; i < a.zeros_array.size(); ++i)
    {
      CAPTURE(i);
      Zeros &a_zeros = a.zeros_array.at(i);
      Zeros &b_zeros = b.zeros_array.at(i);
      diff(a_zeros, b_zeros, check_block_path);
    }
}
}
}
