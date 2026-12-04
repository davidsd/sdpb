#pragma once

#include "Json_String_Element_Parser.hxx"
#include "sdpb_util/Boost_Float.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/input_digits.hxx"

#include <El.hpp>

#include <limits>
#include <string>
#include <type_traits>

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
        PRINT_WARNING("Replacing \"inf\" with ", inf);
        return TFloat(inf);
      }
    if(string_value == "-inf"s)
      {
        constexpr auto minus_inf = -std::numeric_limits<double>::max();
        PRINT_WARNING("Replacing \"-inf\" with ", minus_inf);
        return TFloat(minus_inf);
      }
    // truncate_input_digits
    if constexpr(std::is_same_v<TFloat, El::BigFloat>)
      if(input_digits::flags().truncate_input_digits)
      {
        // The input may carry many more digits than the working precision
        // holds (e.g. an SDP written at 4096 bits and read at 256): GMP would
        // convert all of them (quadratic in their number) and then drop
        // them. Keep the digits the precision can hold plus 20 guard digits:
        // the value changes by less than 1e-20 ulp, i.e. as a truncation
        // instead of GMP's own truncation of the full string.
        const size_t keep
          = size_t(El::gmp::Precision() * 0.30103) + 64 / 3 + 20 + 2;
        if(string_value.size() > keep + 8)
          {
            const size_t e_pos = string_value.find_first_of("eE");
            const size_t mantissa_end
              = e_pos == std::string::npos ? string_value.size() : e_pos;
            const size_t dot = string_value.find('.');
            if(dot != std::string::npos && dot < mantissa_end)
              {
                // first significant digit
                size_t first = 0;
                while(first < mantissa_end
                      && (string_value[first] < '1'
                          || string_value[first] > '9'))
                  ++first;
                const size_t cut = first + keep + 1;
                if(cut > dot && cut < mantissa_end)
                  {
                    std::string truncated(string_value, 0, cut);
                    if(e_pos != std::string::npos)
                      truncated.append(string_value, e_pos,
                                       std::string::npos);
                    return TFloat(truncated);
                  }
              }
          }
      }
    return TFloat(string_value);
  }
};

using Json_BigFloat_Parser = Json_Float_Parser<El::BigFloat>;
using Json_Boost_Float_Parser = Json_Float_Parser<Boost_Float>;
