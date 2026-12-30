#include "diff.hxx"

#include "Float.hxx"
#include "json.hxx"
#include "sdpb/sdpb_util/BuildString.hxx"

#include <catch2/catch_amalgamated.hpp>

#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>

#include <algorithm>
#include <string>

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

// SDPB stops at dualityGapThreshold = 1e-30, and spectrum magnifies what
// changes in the solution's last digits.
const char *const max_root_error = "1e-30";   // relative to max(1, |root|)
const char *const max_lambda_error = "1e-20"; // relative to the largest lambda
const char *const max_error_error = "1e-30";  // "error" itself should be small

Float max_abs(const std::vector<Float_Vector> &vectors)
{
  Float result = 0;
  for(const auto &vector : vectors)
    for(const auto &x : vector)
      result = Max(result, Abs(x));
  return result;
}

bool is_close(const std::vector<Float_Vector> &a,
              const std::vector<Float_Vector> &b, const Float &max_error)
{
  return std::equal(a.begin(), a.end(), b.begin(), b.end(),
                    [&](const Float_Vector &u, const Float_Vector &v) {
                      return std::equal(u.begin(), u.end(), v.begin(), v.end(),
                                        [&](const Float &x, const Float &y) {
                                          return Abs(x - y) <= max_error;
                                        });
                    });
}

// Empty if they agree
std::string
find_difference(const Zeros &a, const Zeros &b, const bool check_block_path)
{
  if(a.zeros.size() != b.zeros.size())
    return Sdpb::BuildString("number of zeros: ", a.zeros.size(), " and ",
                             b.zeros.size());
  for(size_t i = 0; i < a.zeros.size(); ++i)
    {
      const auto &x = a.zeros[i];
      const auto &y = b.zeros[i];
      if(Abs(x.zero - y.zero)
         > Float(max_root_error) * Max(Float(1), Abs(y.zero)))
        return Sdpb::BuildString("zero ", i, ": ", x.zero, " and ", y.zero);
      if(!is_close(x.lambda, y.lambda,
                   Float(max_lambda_error) * max_abs(y.lambda)))
        return Sdpb::BuildString("lambda of zero ", i);
    }
  if(Abs(a.error - b.error) > Float(max_error_error))
    return Sdpb::BuildString("error: ", a.error, " and ", b.error);
  if(check_block_path
     && weakly_canonical(a.block_path) != weakly_canonical(b.block_path))
    return Sdpb::BuildString("block_path: ", a.block_path, " and ",
                             b.block_path);
  return "";
}
}

// Implementation
namespace Test_Util::REQUIRE_Equal
{
std::string
find_spectrum_difference(const fs::path &a_json, const fs::path &b_json,
                         const unsigned int precision,
                         const bool check_block_path)
{
  REQUIRE(a_json != b_json);
  const Float_Binary_Precision float_precision(precision, precision);
  const auto a = Parse_Spectrum_Json(a_json).zeros_array;
  const auto b = Parse_Spectrum_Json(b_json).zeros_array;
  if(a.size() != b.size())
    return Sdpb::BuildString("number of blocks: ", a.size(), " and ",
                             b.size());
  for(size_t i = 0; i < a.size(); ++i)
    {
      const auto difference = find_difference(a[i], b[i], check_block_path);
      if(!difference.empty())
        return Sdpb::BuildString("block ", i, ", ", difference);
    }
  return "";
}

void diff_spectrum(const fs::path &a_json, const fs::path &b_json,
                   const unsigned int precision, const bool check_block_path)
{
  INFO("diff spectrum output");
  CAPTURE(a_json);
  CAPTURE(b_json);
  REQUIRE(find_spectrum_difference(a_json, b_json, precision, check_block_path)
          == "");
}
}
}
