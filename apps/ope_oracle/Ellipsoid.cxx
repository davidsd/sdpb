#include "Ellipsoid.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"

#include "sdpb/sdpb_util/BuildString.hxx"

#include <rapidjson/document.h>
#include <rapidjson/error/en.h>

#include <regex>

namespace Sdpb
{
namespace
{
template <class... Args> [[noreturn]] void fail(const Args &...args)
{
  throw Request_Error(BuildString(args...));
}

// A decimal number or a fraction of integers
BigFloat read_number(const rapidjson::Value &value, const std::string &name)
{
  if(!value.IsString())
    fail(name, " is not a string");
  const std::string text(value.GetString(), value.GetStringLength());
  static const std::regex decimal(
    R"(-?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?)"),
    fraction(R"((-?\d+)/(\d+))");
  if(std::regex_match(text, decimal))
    return BigFloat(text);
  std::smatch parts;
  if(!std::regex_match(text, parts, fraction))
    fail(name, " is not a number: \"", text, "\"");
  const BigFloat denominator(parts[2].str());
  if(denominator == BigFloat(0))
    fail(name, " has the denominator 0");
  return BigFloat(parts[1].str()) / denominator;
}

void read_vector(const rapidjson::Value &value, const std::string &name,
                 Matrix &columns, const int64_t column)
{
  const int64_t n = columns.Height();
  if(!value.IsArray())
    fail(name, " is not an array");
  if(value.Size() != n)
    fail(name, " has ", value.Size(), " components, not ", n);
  for(int64_t i = 0; i < n; ++i)
    columns.Set(i, column,
                read_number(value[i], BuildString(name, "[", i, "]")));
}
}

Ellipsoid read_ellipsoid(const std::string &line, const int64_t n)
{
  rapidjson::Document request;
  request.Parse(line.data(), line.size());
  if(request.HasParseError())
    fail("not JSON: ", rapidjson::GetParseError_En(request.GetParseError()),
         " (character ", request.GetErrorOffset(), ")");
  if(!request.IsObject())
    fail("not a JSON object");
  const rapidjson::Value *center = nullptr, *axes = nullptr;
  for(const auto &member : request.GetObject())
    {
      const std::string name(member.name.GetString(),
                             member.name.GetStringLength());
      const rapidjson::Value **field = name == "center" ? &center
                                       : name == "axes" ? &axes
                                                        : nullptr;
      if(field == nullptr)
        fail("unknown field \"", name, "\"");
      if(*field != nullptr)
        fail("two fields \"", name, "\"");
      *field = &member.value;
    }

  if(center == nullptr)
    fail("no field \"center\"");
  Ellipsoid result{Matrix(n, n)};
  Zero(result.columns);
  read_vector(*center, "center", result.columns, n - 1);
  bool is_zero = true;
  for(int64_t i = 0; i < n; ++i)
    is_zero = is_zero && result.columns.Get(i, n - 1) == BigFloat(0);
  if(is_zero)
    fail("the center is 0");
  if(axes == nullptr)
    return result;
  if(!axes->IsArray())
    fail("axes is not an array");
  if(axes->Size() >= n)
    fail(axes->Size(), " axes, more than ", n - 1);
  for(rapidjson::SizeType k = 0; k < axes->Size(); ++k)
    read_vector((*axes)[k], BuildString("axes[", k, "]"), result.columns, k);
  return result;
}

Matrix region_coefficients(const Ellipsoid &ellipsoid)
{
  const auto &S = ellipsoid.columns;
  const int64_t n = S.Height(), num_pairs = n * (n + 1) / 2;
  // The coefficient of M_ab, a <= b, in (S^T M S)_rs
  const auto coefficient
    = [&S](int64_t r, int64_t s, int64_t a, int64_t b) -> BigFloat {
    BigFloat result = S.Get(a, r) * S.Get(b, s);
    if(a != b)
      result += S.Get(b, r) * S.Get(a, s);
    return result;
  };
  const BigFloat half = BigFloat(1) / BigFloat(2);
  Matrix result(num_pairs, num_pairs);
  for_each_pair(n, [&](int64_t r, int64_t s) {
    const auto p = pair_index(r, s);
    for_each_pair(n, [&](int64_t a, int64_t b) {
      const auto q = pair_index(a, b);
      BigFloat value = coefficient(r, s, a, b);
      if(r == s)
        {
          const BigFloat V_nn = half * coefficient(n - 1, n - 1, a, b);
          value += r == n - 1 ? -V_nn : V_nn;
        }
      result.Set(p, q, value);
    });
  });
  return result;
}

// P = S X S^T + (sum_(k<n) X_kk - X_nn) / 2 center center^T
Matrix dual_matrix(const Ellipsoid &ellipsoid, const Matrix &X)
{
  const auto &S = ellipsoid.columns;
  const int64_t n = S.Height();
  Matrix full_X(n, n);
  BigFloat trace(0);
  for_each_pair(n, [&](int64_t r, int64_t s) {
    const auto p = pair_index(r, s);
    full_X.Set(r, s, X.Get(p, 0));
    full_X.Set(s, r, X.Get(p, 0));
    if(r == s)
      trace += r == n - 1 ? -X.Get(p, 0) : X.Get(p, 0);
  });
  full_X.Set(n - 1, n - 1,
             full_X.Get(n - 1, n - 1) + trace / BigFloat(2));
  Matrix S_X(n, n), result(n, n);
  Gemm(Orientation::NORMAL, Orientation::NORMAL, 1, S, full_X, 0, S_X);
  Gemm(Orientation::NORMAL, Orientation::TRANSPOSE, 1, S_X, S, 0, result);
  return result;
}
}
