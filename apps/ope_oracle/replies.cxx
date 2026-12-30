#include "replies.hxx"
#include "sdpb/sdp_solve/for_each_pair.hxx"

#include "sdpb/sdpb_util/json/Json_Writer.hxx"

#include <algorithm>
#include <sstream>

namespace Sdpb
{
namespace
{
// write_members(writer) writes the keys and values
template <class F> std::string json_object(const F &write_members)
{
  std::ostringstream line;
  rapidjson::OStreamWrapper stream(line);
  Json_Writer writer(stream);
  writer.StartObject();
  write_members(writer);
  writer.EndObject();
  return line.str();
}

// entry(i, j)
template <class F>
void write_matrix(Json_Writer &writer, const int64_t n, const F &entry)
{
  writer.StartArray();
  for(int64_t i = 0; i < n; ++i)
    {
      writer.StartArray();
      for(int64_t j = 0; j < n; ++j)
        writer.BigFloat(entry(i, j));
      writer.EndArray();
    }
  writer.EndArray();
}
}

std::string header(const std::string &matrix_label, const int64_t size)
{
  return json_object([&](Json_Writer &writer) {
    writer.Key("opeMatrix");
    writer.String(matrix_label.c_str());
    writer.Key("size");
    writer.Int64(size);
  });
}

std::string error_reply(const size_t number, const std::string &message)
{
  return json_object([&](Json_Writer &writer) {
    writer.Key("number");
    writer.Uint64(number);
    writer.Key("error");
    writer.String(message.c_str());
  });
}

std::string reply(const Answer &answer)
{
  return json_object([&](Json_Writer &writer) {
    const auto &[number, request, start, solution, M, P] = answer;
    writer.Key("number");
    writer.Uint64(number);
    writer.Key("request");
    writer.RawValue(request.data(), request.size(), rapidjson::kObjectType);
    writer.Key("answered");
    writer.Bool(solve_status(solution.terminate_reason).answered);
    writer.Key("precision");
    writer.Uint64(gmp::Precision());
    writer.Key("terminateReason");
    writer.String(terminate_reason_name(solution.terminate_reason).c_str());
    writer.Key("start");
    writer.String(start.c_str());
    writer.Key("iterations");
    writer.Int64(solution.num_iterations);
    for(const auto &[key, value] :
        {std::pair("primalObjective", &solution.primal_objective),
         std::pair("dualObjective", &solution.dual_objective),
         std::pair("primalError", &solution.primal_error),
         std::pair("dualError", &solution.dual_error)})
      {
        writer.Key(key);
        writer.BigFloat(*value);
      }
    const int64_t n = P.Height();
    writer.Key("M");
    // The entry (r, s), r <= s, comes after those of the columns before s
    write_matrix(writer, n, [&M = M](int64_t i, int64_t j) {
      const auto [r, s] = std::minmax(i, j);
      return M.Get(pair_index(r, s), 0);
    });
    writer.Key("P");
    write_matrix(writer, n,
                 [&P = P](int64_t i, int64_t j) { return P.Get(i, j); });
  });
}
}
