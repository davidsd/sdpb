#include "read_normalization.hxx"

#include "sdpb/sdpb_util/Archive_Reader.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/read_json_document.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <fstream>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <optional>
#include <sstream>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
// All decimal digits of x = M 2^-k. There are at most
// log10(M) + k log10(5) of them (k > 0), or log10(x) + 1.
std::string exact_decimal(const BigFloat &x)
{
  const auto f = x.gmp_float.get_mpf_t();
  const long limbs = std::abs(f->_mp_size), exponent = f->_mp_exp;
  const long integer_limbs = std::max(limbs, exponent);
  const long fraction_limbs = std::max(limbs - exponent, 0L);
  const long digits
    = GMP_NUMB_BITS * (0.302 * integer_limbs + 0.7 * fraction_limbs) + 2;
  // GMP gives no more digits than the precision of a number
  const BigFloat copy(x, mp_bitcnt_t(4 * digits));
  std::ostringstream os;
  os.precision(digits);
  os << copy;
  return os.str();
}
}

SDP_Normalization
make_normalization(const std::vector<BigFloat> &normalization)
{
  SDP_Normalization result{{}, 0};
  result.values.reserve(normalization.size());
  for(size_t i = 0; i < normalization.size(); ++i)
    {
      result.values.push_back(exact_decimal(normalization[i]));
      if(Abs(normalization[i]) > Abs(normalization[result.eliminated]))
        result.eliminated = i;
    }
  SDPB_ASSERT(normalization.at(result.eliminated) != BigFloat(0),
              "The SDP's normalization is zero");
  return result;
}

// Each value keeps all digits of normalization.json, which can be more
// than SDPB's precision: z.txt needs them (sdpb/sdp_solve/z_normalization.hxx).
SDP_Normalization read_normalization_stream(std::istream &normalization_stream)
{
  const auto d
    = read_json_document(normalization_stream, "normalization.json");
  SDPB_ASSERT(d.IsObject() && d.HasMember("normalization")
                && d["normalization"].IsArray() && !d["normalization"].Empty(),
              "Invalid normalization.json");
  const auto norm_array(d["normalization"].GetArray());

  // A string of length L has at most L significant digits
  size_t digits10 = boost_float_thread_default_digits10();
  for(const auto &value : norm_array)
    {
      SDPB_ASSERT(value.IsString(), "Invalid normalization component");
      digits10 = std::max<size_t>(digits10, value.GetStringLength());
    }
  Scoped_Boost_Float_Precision precision(
    std::ceil(digits10 * std::log2(10.0)));

  std::vector<std::string> normalization;
  normalization.reserve(norm_array.Size());
  for(const auto &value : norm_array)
    {
      normalization.emplace_back(value.GetString(), value.GetStringLength());
      SDPB_ASSERT(isfinite(Boost_Float(normalization.back())),
                  "Non-finite normalization component");
    }
  size_t k = 0;
  if(d.HasMember("eliminated"))
    {
      SDPB_ASSERT(d["eliminated"].IsUint64(), "Invalid eliminated component");
      k = d["eliminated"].GetUint64();
    }
  else
    {
      // Legacy files predate the index. Compare their full decimals,
      // never the solver's lower-precision copies.
      for(size_t i = 1; i < normalization.size(); ++i)
        if(abs(Boost_Float(normalization[i]))
           > abs(Boost_Float(normalization[k])))
          k = i;
    }
  SDPB_ASSERT(k < normalization.size() && Boost_Float(normalization[k]) != 0,
              "Missing or zero eliminated component ", k);
  return {std::move(normalization), k};
}

std::optional<SDP_Normalization>
read_normalization(const fs::path &sdp_path, Timers &timers)
{
  Scoped_Timer timer(timers, "read_normalization");
  SDPB_ASSERT(fs::exists(sdp_path), "SDP path does not exist: ", sdp_path);

  const std::string normalization_name("normalization.json");
  if(is_regular_file(sdp_path))
    {
      Archive_Reader reader(sdp_path);
      while(reader.next_entry())
        {
          if(normalization_name == archive_entry_pathname(reader.entry_ptr))
            {
              std::istream stream(&reader);
              return read_normalization_stream(stream);
            }
        }
    }
  else
    {
      auto normalization_path = sdp_path / normalization_name;
      if(exists(normalization_path))
        {
          std::ifstream normalization_stream(normalization_path);
          return read_normalization_stream(normalization_stream);
        }
    }
  return {};
}
}
