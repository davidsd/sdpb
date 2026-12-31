#pragma once

#include "Json_String_Element_Parser.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <limits>
#include <type_traits>

namespace Sdpb
{
template <class TFloat>
class Json_Float_Parser final : public Json_String_Element_Parser<TFloat>
{
public:
  using typename Json_String_Element_Parser<TFloat>::value_type;

  Json_Float_Parser(
    const bool skip, const std::function<void(value_type &&)> &on_parsed,
    const std::function<void()> &on_skipped = [] {})
      : Json_String_Element_Parser<TFloat>(skip, on_parsed, on_skipped)
  {}

  bool binary_number(mpf_srcptr value) override
  {
    if(!this->skip)
      {
        if constexpr(std::is_same_v<TFloat, BigFloat>)
          mpf_set(this->result.gmp_float.get_mpf_t(), value);
        else if constexpr(std::is_same_v<TFloat, Boost_Float>)
          {
            Boost_Float number;
            mpfr_set_f(number.backend().data(), value, MPFR_RNDN);
            SDPB_ASSERT(isfinite(number)
                          && (mpf_sgn(value) == 0 || number != 0),
                        "CBOR number outside MPFR range");
            this->result = std::move(number);
          }
        else
          SDPB_LOGIC_ERROR("Unsupported binary number type");
      }
    this->on_end();
    return true;
  }

protected:
  TFloat from_string(const std::string &string_value) override
  {
    // GMP does not have inf or nan, so we approximate inf
    // with max double.
    // TODO throw error instead?
    using namespace std::string_literals;
    if(string_value == "inf"s)
      {
        constexpr auto inf = std::numeric_limits<double>::max();
        SDPB_PRINT_WARNING("Replacing \"inf\" with ", inf);
        return TFloat(inf);
      }
    if(string_value == "-inf"s)
      {
        constexpr auto minus_inf = -std::numeric_limits<double>::max();
        SDPB_PRINT_WARNING("Replacing \"-inf\" with ", minus_inf);
        return TFloat(minus_inf);
      }
    return TFloat(string_value);
  }
};

using Json_BigFloat_Parser = Json_Float_Parser<BigFloat>;
using Json_Boost_Float_Parser = Json_Float_Parser<Boost_Float>;
}
